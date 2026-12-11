# unitrisat-gpu

Exact CUDA simplex-intersection search with automatic CPU fallback, for
unitrisat.

> Implementation crate of [unitrisat](https://crates.io/crates/unitrisat). It
> has no stable API and may change in any release; use `unitrisat` with its
> `cuda` feature instead.

## What it provides

- The intersecting pairs of a set of lattice simplices, computed on an NVIDIA
  GPU with exact integer arithmetic (no floating-point decisions).
- A streaming variant for unitrisat's incremental solving mode.
- Automatic fallback to the exact CPU implementation when CUDA is
  unavailable, the input is unsupported, or any device step fails. No partial
  GPU result is ever used.

## Build requirements

None beyond Rust. The `cuda` feature loads the CUDA driver and NVRTC at run
time (through `cudarc`), so no CUDA toolkit, headers or `nvcc` are needed to
build. At run time the driver and NVRTC libraries must be on the loader path,
for example through `LD_LIBRARY_PATH` on Linux. Without the feature, every
call uses the CPU.

Design, integer-safety and verification notes:
[docs/GPU.md](https://github.com/rlauff/UniTriSat-rust/blob/main/docs/GPU.md).

## License

GPL-3.0-only.
