"""Test child for run_capped: writes a large file in 4 MB chunks. Usage: bigwrite.py <path> <megabytes>"""
import os
import sys

path, mb = sys.argv[1], int(sys.argv[2])
buf = os.urandom(4 * 1024 * 1024)
with open(path, "wb") as f:
    for _ in range(0, mb, 4):
        f.write(buf)
print(f"python WROTE {os.path.getsize(path) // (1024 * 1024)} MB", flush=True)
