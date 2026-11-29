#!/usr/bin/env python3
"""
AQ6317 acquisition (pyvisa-py) over a USBTMC GPIB adapter (UsbGpib, shows up as
USB0::...::INSTR, found automatically) or a Prologix GPIB-USB adapter
(--resource ASRL/dev/ttyUSB0::INSTR), for setups without polarization paddles:
Sagnac loop, step-0 split/reference spectra, or any fixed configuration.

Examples
  python3 OSA_zajem.py --check
      connect, print the OSA identity and its current settings, do nothing else

  python3 OSA_zajem.py --out Sagnac_30m_L --start 1570 --stop 1715 --res 0.2 \
      --points 1001 --sens SHI1 --n 5 --quick-look --note "Sagnac, OVP-15 in loop, 30 m EDF"

  python3 OSA_zajem.py --out Step0_portC --start 1570 --stop 1715 --res 0.2 \
      --points 1001 --sens SHI1 --n 3 --note "step 0, coupler port C"

  python3 OSA_zajem.py --simulate --out sim_test --n 3 --quick-look
      dry run without instruments

What it does differently from OSA_polarizer_works_trace_A_only.py
  * Settings are sent and then read back (STAWL?, STPWL?, RESLN?, SMPL?, AVG?).
    A mismatch stops the run before any data is taken.
  * Sweep end: SGL, then SWEEP? is polled until the OSA reports 0 (stopped)
    (default with the USBTMC adapter, --wait sweep). With Prologix the default is
    SRQ1, SGL, then serial poll until the status byte is 65, following the AQ6317B
    manual's programming example (--wait srq). --wait fixed restores the old fixed sleep.
  * Every trace is checked: the point count the OSA declares must equal the number
    of values received, both traces must be equally long, and the wavelengths must
    increase with a uniform step inside the requested range. A failed check repeats
    the read (the trace is still in the OSA) up to --retries times.
  * Files are written as <n>.csv.tmp and renamed, existing files are never
    overwritten, so rerunning the same command continues an interrupted run.
  * acquisition_log.jsonl stores the identity, read-back settings, note, and for
    every sweep the time, sweep duration, status bytes seen and read attempts.
  * Ports are closed on Ctrl-C or error.

CSV layout is the same as before (header row, point-count row, wavelength;level
rows), so the existing diff and analysis scripts read the files unchanged.

Command sources: AQ6317 manual Table 2-1/2-2 (STAWL, STPWL, RESLN, SMPL, SNHD/SNAT/
SMID/SHI1-3, AVG?, SGL, ACTV, WRTA, WDATA/LDATA, *IDN?); AQ6317B manual ch. 9
(SRQ1/SRQ0, programming example); Prologix GPIB-USB manual 6.0 (++mode, ++addr,
++auto, ++eos, ++eoi, ++read eoi, ++read_tmo_ms, ++spoll, ++clr, ++ver).
Not verified on the instrument yet: the AVG set syntax and the sweep-end
status byte on your unit. The read-back check and the log show both on the
first run.
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

SCRIPT_VERSION = "OSA_zajem.py 1.1 (2026-11-17)"
C0 = 299_792_458.0
RES_ALLOWED = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)   # nm, AQ6317 resolution settings
SENS_CODES = ("SNHD", "SNAT", "SMID", "SHI1", "SHI2", "SHI3")
DONE_MASK = 0x41          # status byte 65 = 0x41 in the manual's SRQ1 / SGL / poll example
NUM_RE = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


class ReadError(Exception):
    """A trace reply that fails a check; the read is repeated."""


class OSAError(Exception):
    """A problem that stops the run."""


# --------------------------------------------------------------------------- checks
def parse_trace(raw):
    """'N,v1,v2,...' -> list of N floats. Raises ReadError if anything is off."""
    tokens = [t.strip() for t in raw.replace("\r", "").replace("\n", "").split(",")]
    tokens = [t for t in tokens if t]
    if len(tokens) < 3:
        raise ReadError("empty or short reply ({} tokens)".format(len(tokens)))
    try:
        vals = [float(t) for t in tokens]
    except ValueError as e:
        raise ReadError("unparseable value ({}); is the data header switched on?".format(e))
    n = vals[0]
    if not float(n).is_integer() or int(n) != len(vals) - 1:
        raise ReadError("OSA declared {:g} points, received {}".format(n, len(vals) - 1))
    return vals[1:]


def check_trace(wl, lv, start, stop):
    if len(wl) != len(lv):
        raise ReadError("{} wavelengths but {} levels".format(len(wl), len(lv)))
    wl = np.asarray(wl)
    d = np.diff(wl)
    step = float(np.median(d))
    if np.any(d <= 0):
        raise ReadError("wavelengths not strictly increasing")
    if np.any(np.abs(d - step) > 0.5 * step):
        raise ReadError("non-uniform wavelength step (missing points)")
    if abs(wl[0] - start) > 2 * step or abs(wl[-1] - stop) > 2 * step:
        raise ReadError("range {:.3f}-{:.3f} nm does not match {:.3f}-{:.3f} nm".format(wl[0], wl[-1], start, stop))
    return step


def first_number(text):
    m = NUM_RE.search(text or "")
    return float(m.group()) if m else None


# --------------------------------------------------------------------------- instrument
class PrologixOSA:
    def __init__(self, resource, gpib_addr, timeout_ms=60000):
        import pyvisa
        self.rm = pyvisa.ResourceManager("@py")
        self.dev = self.rm.open_resource(resource)
        self.dev.timeout = timeout_ms
        self.dev.read_termination = None
        for cmd in ("++mode 1", "++addr {}".format(gpib_addr), "++auto 0", "++eos 0",
                    "++eoi 1", "++read_tmo_ms 3000"):
            self.dev.write(cmd)
        self.dev.write("++clr")
        time.sleep(0.3)

    def write(self, cmd):
        self.dev.write(cmd)

    def _read(self, timeout_ms=None):
        old = self.dev.timeout
        if timeout_ms is not None:
            self.dev.timeout = timeout_ms
        try:
            return self.dev.read_raw().decode("ascii", errors="replace").strip()
        finally:
            self.dev.timeout = old

    def query(self, cmd, timeout_ms=None):
        self.dev.write(cmd)
        self.dev.write("++read eoi")
        return self._read(timeout_ms)

    def adapter_version(self):
        self.dev.write("++ver")
        return self._read(5000)

    def spoll(self):
        self.dev.write("++spoll")
        return int(first_number(self._read(5000)))

    def clear(self):
        self.dev.write("++clr")
        time.sleep(0.1)

    def close(self):
        try:
            self.write("SRQ0")
        finally:
            self.dev.close()


class UsbtmcOSA:
    """USBTMC GPIB adapter (UsbGpib): pyvisa talks to the OSA directly, no ++ commands.
    The adapter finds the GPIB address itself; it is part of the resource name."""

    def __init__(self, resource="auto", timeout_ms=60000):
        import pyvisa
        self.rm = pyvisa.ResourceManager("@py")
        if resource == "auto":
            found = [r for r in self.rm.list_resources() if r.startswith("USB") and "AQ6317" in r.upper()]
            if not found:
                raise OSAError("no AQ6317 found on USB (resources: {}). Is the adapter attached "
                               "to WSL (usbipd attach --wsl --busid ...)?".format(self.rm.list_resources()))
            resource = found[0]
        self.resource = resource
        self.dev = self.rm.open_resource(resource)
        self.dev.timeout = timeout_ms

    def write(self, cmd):
        self.dev.write(cmd)

    def query(self, cmd, timeout_ms=None):
        old = self.dev.timeout
        if timeout_ms is not None:
            self.dev.timeout = timeout_ms
        try:
            return self.dev.query(cmd).strip()
        finally:
            self.dev.timeout = old

    def adapter_version(self):
        return "USBTMC " + self.resource

    def spoll(self):
        try:
            return int(self.dev.read_stb())
        except Exception as e:
            raise OSAError("serial poll not available on this adapter ({}); use --wait sweep".format(e))

    def clear(self):
        # No device clear: pyvisa-py's USBTMC clear is not supported by the UsbGpib
        # adapter and left it hanging (every read timed out until replugged).
        time.sleep(0.1)

    def close(self):
        self.dev.close()


class SimOSA:
    """Stands in for the OSA in --simulate: a polarizer-in-loop Sagnac spectrum
    (DGD 1.0 ps on a falling source spectrum) with random byte loss in replies."""

    def __init__(self, fault_rate=0.15, seed=1):
        self.rng = np.random.default_rng(seed)
        self.s = dict(STAWL=1570.0, STPWL=1715.0, RESLN=0.2, SMPL=1001.0, AVG=1.0)
        self.fault_rate = fault_rate
        self.polls_left = 0
        self.trace = None

    def write(self, cmd):
        m = re.match(r"\s*(STAWL|STPWL|RESLN|SMPL|AVG)\s*([-+\d.]+)", cmd.upper())
        if m:
            self.s[m.group(1)] = float(m.group(2))
        elif cmd.upper().startswith("SGL"):
            self.polls_left = 3
            n = int(self.s["SMPL"]) or 1001
            wl = np.round(np.linspace(self.s["STAWL"], self.s["STPWL"], n), 3)
            tau = 1.0e-12
            fringe = 0.03 + 0.25 * np.sin(np.pi * C0 * tau / (wl * 1e-9)) ** 2
            lv = -40 - 0.13 * (wl - wl[0]) + 10 * np.log10(fringe / 0.28) + self.rng.normal(0, 0.05, n)
            self.trace = (wl, np.round(lv, 2))

    def query(self, cmd, timeout_ms=None):
        c = cmd.strip().upper()
        if c == "*IDN?":
            return "SIMULATED,AQ6317,0,0"
        if c == "SWEEP?":
            self.polls_left -= 1
            return "1" if self.polls_left > 0 else "0"
        if c.endswith("?") and c[:-1] in self.s:
            return "{:.2f}".format(self.s[c[:-1]])
        if c in ("WDATA", "LDATA"):
            vals = self.trace[0] if c == "WDATA" else self.trace[1]
            s = "{},".format(len(vals)) + ",".join("{}".format(v) for v in vals)
            if self.rng.random() < self.fault_rate:
                i = int(self.rng.integers(len(s) // 4, 3 * len(s) // 4))
                s = s[:i] + s[i + int(self.rng.integers(5, 60)):]
            return s
        return ""

    def adapter_version(self):
        return "simulated Prologix"

    def spoll(self):
        self.polls_left -= 1
        return 65 if self.polls_left <= 0 else 0

    def clear(self):
        pass

    def close(self):
        pass


# --------------------------------------------------------------------------- operations
def read_settings(osa):
    out = {}
    for key in ("STAWL", "STPWL", "RESLN", "SMPL", "AVG"):
        try:
            out[key] = first_number(osa.query(key + "?", timeout_ms=5000))
        except Exception as e:                      # keep going; report what failed
            out[key] = None
            out[key + "_error"] = str(e)
    return out


def configure(osa, a):
    """Send the requested settings, then read them back."""
    osa.write("ACTV A")
    osa.write("WRTA")
    osa.write("STAWL {:.2f}".format(a.start))       # form used by the thesis scripts
    osa.write("STPWL {:.2f}".format(a.stop))
    if a.res is not None:
        osa.write("RESLN{:.2f}".format(a.res))
    if a.points is not None:
        osa.write("SMPL{:d}".format(a.points))
    if a.avg is not None:
        osa.write("AVG{:d}".format(a.avg))
    if a.sens is not None:
        osa.write(a.sens)                            # no query exists for sensitivity
    time.sleep(0.5)
    got = read_settings(osa)
    wanted = {"STAWL": a.start, "STPWL": a.stop, "RESLN": a.res,
              "SMPL": a.points, "AVG": a.avg}
    problems = []
    for key, want in wanted.items():
        if want is None:
            continue
        have = got.get(key)
        tol = 0.011 if key in ("STAWL", "STPWL") else 1e-6 * max(1.0, abs(want))
        if have is None or abs(have - want) > tol:
            problems.append("{}: sent {}, OSA reports {}".format(key, want, have))
    return got, problems


def wait_for_sweep(osa, a):
    """Start a single sweep and return (seconds waited, status bytes seen)."""
    if a.wait == "fixed":
        osa.write("SGL")
        time.sleep(a.sweep_wait)
        return a.sweep_wait, []
    if a.wait == "sweep":
        # SWEEP? = 0 means stopped. Count the sweep as done only after it was seen
        # running, so a poll that comes before the sweep starts is not taken as the end.
        osa.write("SGL")
        t0 = time.time()
        seen = []
        time.sleep(0.2)
        while True:
            st = first_number(osa.query("SWEEP?", timeout_ms=5000))
            if st not in seen:
                seen.append(st)
            if st == 0 and any(s not in (0, None) for s in seen):
                return time.time() - t0, seen
            if st == 0 and time.time() - t0 > 10:
                raise OSAError("SWEEP? never reported a running sweep after SGL (seen: {}). "
                               "Rerun with --wait fixed --sweep-wait <s>.".format(seen))
            if time.time() - t0 > a.sweep_timeout:
                raise OSAError("sweep did not end within {} s (seen: {})".format(a.sweep_timeout, seen))
            time.sleep(a.poll)
    osa.write("SRQ1")
    osa.spoll()                                      # clear a pending request first
    osa.write("SGL")
    t0 = time.time()
    seen = []
    while True:
        time.sleep(a.poll)
        stb = osa.spoll()
        if stb not in seen:
            seen.append(stb)
        if stb & DONE_MASK == DONE_MASK:
            return time.time() - t0, seen
        if time.time() - t0 > a.sweep_timeout:
            raise OSAError("no sweep-end status byte within {} s (seen: {}). "
                           "Rerun with --wait fixed --sweep-wait <s>.".format(a.sweep_timeout, seen))


def read_trace(osa, a):
    errors = []
    for attempt in range(1, a.retries + 1):
        try:
            osa.clear()
            wl = parse_trace(osa.query("WDATA"))
            time.sleep(0.3)
            lv = parse_trace(osa.query("LDATA"))
            step = check_trace(wl, lv, a.start, a.stop)
            return wl, lv, step, attempt, errors
        except ReadError as e:
            errors.append(str(e))
            time.sleep(0.5)
    raise ReadError("; ".join(errors))


def quick_delay_ps(wl_nm, lv_dbm):
    """Quick look only: Fourier delay peak of the detrended linear trace over optical
    frequency. One-fringe periodicity gives one peak at the DGD."""
    wl = np.asarray(wl_nm) * 1e-9
    nu = C0 / wl
    o = np.argsort(nu)
    nu, y = nu[o], np.asarray(lv_dbm)[o]
    base = np.polyval(np.polyfit(nu - nu.mean(), y, 3), nu - nu.mean())
    lin = 10 ** ((y - base) / 10)
    grid = np.linspace(nu[0], nu[-1], 4096)
    s = np.interp(grid, nu, lin)
    s = (s - s.mean()) * np.hanning(s.size)
    spec = np.abs(np.fft.rfft(s, n=16 * s.size))
    f = np.fft.rfftfreq(16 * s.size, grid[1] - grid[0])
    sel = f > 2.0 / (grid[-1] - grid[0])
    return float(f[sel][np.argmax(spec[sel])] * 1e12), float(1e12 / (grid[-1] - grid[0]))


def write_csv(path, wl, lv):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        fh.write("Wavelength (nm);Intensity (dBm)\n")
        fh.write("{0};{0}\n".format(float(len(wl))))          # point-count row, as before
        for w, v in zip(wl, lv):
            fh.write("{};{}\n".format(w, v))
    os.replace(tmp, path)


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="print identity and current settings, then exit")
    ap.add_argument("--out", help="output folder (files 1.csv, 2.csv, ...)")
    ap.add_argument("--n", type=int, default=1, help="number of sweeps")
    ap.add_argument("--start", type=float, default=1570.0, help="start wavelength, nm")
    ap.add_argument("--stop", type=float, default=1715.0, help="stop wavelength, nm")
    ap.add_argument("--res", type=float, default=None, help="resolution, nm: " + ", ".join(str(r) for r in RES_ALLOWED))
    ap.add_argument("--points", type=int, default=None, help="sampling points, 11-20001 (0 = auto)")
    ap.add_argument("--sens", choices=SENS_CODES, default=None, help="sensitivity code")
    ap.add_argument("--avg", type=int, default=None, help="averaging times, 1-1000")
    ap.add_argument("--wait", choices=("sweep", "srq", "fixed"), default=None,
                    help="how to detect the sweep end (default: sweep for USBTMC, srq for Prologix)")
    ap.add_argument("--sweep-wait", type=float, default=60.0, help="seconds after SGL with --wait fixed")
    ap.add_argument("--sweep-timeout", type=float, default=900.0, help="give up after this many seconds with --wait srq")
    ap.add_argument("--poll", type=float, default=1.0, help="seconds between serial polls")
    ap.add_argument("--retries", type=int, default=3, help="read attempts per sweep")
    ap.add_argument("--pause", type=float, default=0.0, help="seconds between sweeps")
    ap.add_argument("--resource", default="auto",
                    help="pyvisa resource: auto (find the AQ6317 on a USBTMC adapter), USB0::...::INSTR, "
                         "or ASRL/dev/ttyUSB0::INSTR for a Prologix adapter")
    ap.add_argument("--gpib", type=int, default=5, help="GPIB address of the OSA (Prologix only)")
    ap.add_argument("--note", default="", help="free text stored in the log (setup, fiber, source, port ...)")
    ap.add_argument("--quick-look", action="store_true", help="print a Fourier delay estimate after each sweep")
    ap.add_argument("--no-verify", action="store_true", help="continue even if a read-back setting differs")
    ap.add_argument("--simulate", action="store_true", help="run without instruments")
    a = ap.parse_args()

    if a.res is not None and a.res not in RES_ALLOWED:
        ap.error("--res must be one of {}".format(RES_ALLOWED))
    if a.points is not None and not (a.points == 0 or 11 <= a.points <= 20001):
        ap.error("--points must be 0 (auto) or 11-20001")
    if a.avg is not None and not 1 <= a.avg <= 1000:
        ap.error("--avg must be 1-1000")
    if not a.check and not a.out:
        ap.error("--out is required unless --check is given")
    if a.stop <= a.start:
        ap.error("--stop must be larger than --start")

    osa = None
    try:
        prologix = a.resource.upper().startswith("ASRL")
        if a.wait is None:
            a.wait = "srq" if prologix and not a.simulate else "sweep"
        if a.simulate:
            osa = SimOSA()
        elif prologix:
            osa = PrologixOSA(a.resource, a.gpib)
        else:
            osa = UsbtmcOSA(a.resource)
        if a.simulate:
            a.poll = 0.0
        idn = osa.query("*IDN?", timeout_ms=5000)
        print("OSA: {}".format(idn or "(no reply to *IDN?)"))
        if a.check:
            print("Adapter: {}".format(osa.adapter_version()))
            for k, v in read_settings(osa).items():
                print("  {:6s} {}".format(k, v))
            return 0

        settings, problems = configure(osa, a)
        print("Settings read back: " + ", ".join("{}={}".format(k, v) for k, v in settings.items() if not k.endswith("_error")))
        if problems:
            msg = "Read-back mismatch: " + "; ".join(problems)
            if not a.no_verify:
                raise OSAError(msg + ". Check the command on the front panel, or rerun with --no-verify.")
            print("WARNING: " + msg)

        os.makedirs(a.out, exist_ok=True)
        log_path = os.path.join(a.out, "acquisition_log.jsonl")

        def log(**kw):
            with open(log_path, "a") as fh:
                fh.write(json.dumps(dict(time=time.strftime("%Y-%m-%dT%H:%M:%S"), **kw)) + "\n")

        log(event="start", script=SCRIPT_VERSION, idn=idn, settings_read_back=settings,
            sensitivity_sent=a.sens, wait=a.wait, note=a.note, simulate=a.simulate,
            args={k: v for k, v in vars(a).items() if k not in ("check",)})

        written = present = 0
        for i in range(1, a.n + 1):
            path = os.path.join(a.out, "{}.csv".format(i))
            if os.path.exists(path):
                present += 1
                continue
            t_start = time.time()
            waited, seen = wait_for_sweep(osa, a)
            try:
                wl, lv, step, attempts, errors = read_trace(osa, a)
            except ReadError as e:
                log(event="read_failed", sweep=i, errors=str(e))
                print("sweep {}: read failed after {} attempts ({}); sweeping again".format(i, a.retries, e))
                waited, seen = wait_for_sweep(osa, a)
                wl, lv, step, attempts, errors = read_trace(osa, a)    # a second failure stops the run
            write_csv(path, wl, lv)
            written += 1
            entry = dict(event="sweep", sweep=i, file=os.path.basename(path), started=t_start,
                         sweep_s=round(waited, 1), status_bytes=seen, read_attempts=attempts,
                         read_errors=errors, points=len(wl), step_nm=round(step, 4),
                         level_min_dbm=min(lv), level_max_dbm=max(lv),
                         points_below_minus100_dbm=int(np.sum(np.asarray(lv) < -100)))
            line = "sweep {}/{}: {} points, {:.1f}-{:.1f} dBm, sweep {:.0f} s".format(
                i, a.n, len(wl), min(lv), max(lv), waited)
            if attempts > 1:
                line += ", {} read attempts".format(attempts)
            if a.quick_look:
                d, r = quick_delay_ps(wl, lv)
                entry.update(quick_delay_ps=round(d, 4), quick_resolution_ps=round(r, 4))
                line += ", quick delay {:.3f} ps (resolution {:.3f} ps)".format(d, r)
            log(**entry)
            print(line, flush=True)
            if a.pause and i < a.n:
                time.sleep(a.pause)
        log(event="end", written=written, already_present=present)
        print("Done: {} new, {} already present. Log: {}".format(written, present, log_path))
        return 0
    except KeyboardInterrupt:
        print("\nInterrupted. Rerun the same command to continue.")
        return 130
    except (OSAError, ReadError) as e:
        print("STOPPED: {}".format(e))
        return 1
    except Exception as e:
        # pyvisa-py raises VisaIOError on a read timeout, but a plain ValueError
        # ("Operation timed out") when a USBTMC write times out
        if type(e).__name__ != "VisaIOError" and not (isinstance(e, ValueError) and "timed out" in str(e)):
            raise
        print("STOPPED: communication error ({}). If every command times out, unplug and "
              "replug the GPIB adapter (or usbipd detach/attach) and run --check.".format(e))
        return 1
    finally:
        if osa is not None:
            try:
                osa.close()
            except Exception:
                pass


if __name__ == "__main__":
    sys.exit(main())