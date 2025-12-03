# FxLMS Active Noise Control System

An ANC (Active Noise Control) implementation using the FxLMS for Rasperry Pi 4B.

## Dependencies

- GCC compiler
- PortAudio library
- Python 3 with NumPy and Matplotlib (for visualization)

## Building

```bash
gcc main.c FxLMS.c audio_io.c -O3 -lportaudio -lm -o main.exe
```

## Usage

1. Set `USE_REALTIME_ANC` in `main.c` (1 for RealTime and 0 for Simulation)
2. Rebuild and run
3. Hardware requirement: 2 input channels (reference + error mics), 1 output channel (speaker)

## Configuration

Edit in `main.c`:
- `M = 128` - Filter length
- `SAMPLE_RATE = 8000` - Sampling rate (Hz)
- `FRAME_SIZE = 64` - Buffer size
- `mu` - Step size

## File Structure

- `main.c` - Main program
- `FxLMS.c/h` - Algorithm implementation
- `audio_io.c/h` - Audio I/O wrapper
- `plot_results.py` - Visualization script
