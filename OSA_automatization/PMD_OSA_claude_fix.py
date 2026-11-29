import pyvisa
import serial
import time
from time import sleep
import csv
import os
import random
import sys

# --- CONFIGURATION ---
ARDUINO_PORT = '/dev/ttyACM0'  
ARDUINO_BAUD = 9600
N_MEASUREMENTS = 100
OUTPUT_DIR = 'PMD_entire_spectrum'
GPIB_ADDR = 5       # Ensure this matches your OSA setting
SWEEP_TIME = 90     # Hardcoded wait time for the sweep in seconds

os.makedirs(OUTPUT_DIR, exist_ok=True)

# --- 1. CONNECT TO ARDUINO ---
try:
    print(f"Connecting to Arduino on {ARDUINO_PORT}...")
    ser = serial.Serial(ARDUINO_PORT, ARDUINO_BAUD, timeout=1)
    ser.dtr = True
    ser.rts = True
    print("  -> Resetting Arduino... (5s)")
    time.sleep(5) 
    ser.reset_input_buffer()
except Exception as e:
    print(f"Error connecting to Arduino: {e}")
    sys.exit(1)

# --- 2. CONNECT TO OSA ---
rm = pyvisa.ResourceManager("@py")
try:
    print("Connecting to OSA via Prologix...")
    osa = rm.open_resource('ASRL/dev/ttyUSB0::INSTR')
    
    # Increase timeout for sweeping
    osa.timeout = 120000 
    osa.read_termination = None
    
    # PROLOGIX INITIALIZATION
    osa.write(f"++addr {GPIB_ADDR}")
    osa.write("++mode 1")     # Controller mode
    osa.write("++auto 0")     # Auto-read off 
    osa.write("++eos 2")      # Use LF (Line Feed) - Ando preference
    osa.write("++clr")        # Clear adapter buffers
    
    # OSA INITIALIZATION
    osa.write("REN")          # Remote Enable
    osa.write("FORM1")        # FORCE ASCII FORMAT
    osa.write("ACTV A")       # Set Trace A as active
    osa.write("WRTA")         # FORCE Trace A into WRITE mode (Crucial!)
    
    print("  -> Verifying Link...")
    osa.write("*IDN?")
    osa.write("++read eoi")
    time.sleep(0.5)
    idn = osa.read_raw().decode('utf-8', errors='ignore').strip()
    print(f"  -> SUCCESS: Connected to {idn}")

    # SETUP SWEEP RANGE
    wstart, wstop = 1230, 1730
    osa.write(f"STAWL {wstart}")
    osa.write(f"STPWL {wstop}")
    
except Exception as e:
    print(f"Error connecting to OSA: {e}")
    ser.close()
    sys.exit(1)

# --- HELPER: POLARIZATION CONTROL ---
def scramble_polarization(serial_conn):
    try:
        angles = [random.randint(1, 90) for _ in range(3)]
        motors = [b'x', b'y', b'z'] 
        print(f"  > Setting Pol: {angles}")
        for motor_char, angle in zip(motors, angles):
            serial_conn.write(motor_char)
            time.sleep(0.5)
            while serial_conn.in_waiting > 0: 
                serial_conn.read(serial_conn.in_waiting)
            
            serial_conn.write(bytes([angle]))
            time.sleep(0.5)
            while serial_conn.in_waiting > 0: 
                serial_conn.read(serial_conn.in_waiting)
    except Exception as e:
        print(f"  Error moving polarizer: {e}")

# --- HELPER: POINT-BY-POINT DATA RETRIEVAL ---
def read_point_by_point(instrument):
    try:
        # 1. Ask the OSA how many points it just swept (SNPT instead of SMPL)
        instrument.write("SNPT?")
        instrument.write("++read eoi")
        resp = instrument.read_raw().decode('utf-8', errors='ignore').strip()
        
        try:
            n_points = int(float(resp))
            if n_points <= 0:
                print("    Trace reported 0 points. Forcing default 1001 points.")
                n_points = 1001
            else:
                print(f"    Trace contains {n_points} points.")
        except ValueError:
            n_points = 1001
            print(f"    Could not parse point count, defaulting to {n_points} points.")
            
        wavelengths = []
        intensities = []
        
        # 2. Temporarily lower timeout so the loop runs fast
        original_timeout = instrument.timeout
        instrument.timeout = 2000  
        
        # 3. Ando uses 1-based indexing for data points
        for idx in range(1, n_points + 1):
            if idx % 100 == 0:
                sys.stdout.write(f"\r    Reading Point {idx}/{n_points}   ")
                sys.stdout.flush()
            
            # Request Wavelength at index
            instrument.write(f"WDAT {idx}")
            instrument.write("++read eoi")
            w_str = instrument.read_raw().decode('utf-8', errors='ignore').strip()
            
            # Request Intensity at index
            instrument.write(f"LDAT {idx}")
            instrument.write("++read eoi")
            l_str = instrument.read_raw().decode('utf-8', errors='ignore').strip()
            
            # If we hit empty points at the end, break cleanly
            if not w_str and not l_str and idx > 100:
                break
                
            if w_str and l_str:
                try:
                    wavelengths.append(float(w_str))
                    intensities.append(float(l_str))
                except ValueError:
                    pass

        instrument.timeout = original_timeout
        print(f"\r    Read complete: {len(wavelengths)} points.          ")
        return wavelengths, intensities

    except Exception as e:
        print(f"\n  Point-by-point Error: {e}")
        return [], []

# --- MAIN LOOP ---
print(f"\nStarting {N_MEASUREMENTS} measurements...")

for i in range(1, N_MEASUREMENTS + 1):
    print(f"\nMeasurement {i}/{N_MEASUREMENTS}")
    
    # A. Scramble
    scramble_polarization(ser)
    
    # B. Settle
    sleep(2) 
    
    # C. Sweep with Hardcoded Timer
    print(f"  Starting sweep... waiting {SWEEP_TIME} seconds.")
    # Ensure Trace A is actively writing before we sweep
    osa.write("WRTA")
    osa.write("SGL")
    
    # Visual countdown timer
    for remaining in range(SWEEP_TIME, 0, -1):
        sys.stdout.write(f"\r  Sweeping... {remaining}s remaining   ")
        sys.stdout.flush()
        sleep(1)
    print("\n  Sweep complete!")
    
    # D. Read & Save (Point-by-Point)
    try:
        print("  Retrieving data...")
        valovna, jakost = read_point_by_point(osa)
        
        if not valovna or not jakost:
            print("  Error: No data received for this iteration. Skipping save.")
            continue
            
        filename = f'{i}.csv'
        filepath = os.path.join(OUTPUT_DIR, filename)
        
        min_len = min(len(valovna), len(jakost))
        data_rows = zip(valovna[:min_len], jakost[:min_len])
        
        with open(filepath, 'w', newline='') as csvfile:
            writer = csv.writer(csvfile, delimiter=';')
            writer.writerow(['Wavelength (nm)', 'Intensity (dBm)'])
            writer.writerows(data_rows)
            
        print(f"  Saved: {filename} ({min_len} points)")

    except Exception as e:
        print(f"  Error reading/saving data: {e}")

# --- CLEANUP ---
print("-" * 40)
print("Finished.")
ser.close()
osa.close()