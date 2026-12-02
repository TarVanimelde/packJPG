# packJPG WebAssembly (`contrib/wasm`)

Portable, in-memory WebAssembly build of `packJPG` producing **100% bit-identical `.pjg` and `.jpg` bitstreams** across Browser, Web Worker, Node.js, Deno, and Bun.

## Building & Testing

Requires the [Emscripten SDK (`em++`)](https://emscripten.org/docs/getting_started/downloads.html) and Node.js `>= 18`:

```bash
make -C contrib/wasm all test
```

Compiled outputs (`packjpg.wasm` and `packjpg.js`) use:
- `-DPJG_MEMORY_ONLY` + `-sFILESYSTEM=0` (pure in-memory codec, zero POSIX virtual-FS bloat)
- `-msimd128` (128-bit Wasm SIMD auto-vectorization)
- `-fwasm-exceptions` (native WebAssembly Exception Handling)
- `-sALLOW_MEMORY_GROWTH=1` (`16 MiB` initial, up to `1 GiB` for high-megapixel JPEGs)

## JavaScript / TypeScript Usage

```js
import initPackJPG from './index.mjs';

const pjg = await initPackJPG();
console.log(pjg.version()); // "packJPG v2.5n"

// Compress JPEG Uint8Array -> PJG Uint8Array
const pjgBytes = pjg.compress(jpegBytes, { discardMeta: false, errTol: 1 });

// Decompress PJG Uint8Array -> bit-identical JPEG Uint8Array
const restoredJpg = pjg.decompress(pjgBytes);

// Or auto-detect direction from magic bytes (0xFF 0xD8 vs 'JS')
const converted = pjg.convert(inputBytes);
```

> **Tip (Browsers):** Run `initPackJPG()` inside a standard Web `Worker` so multi-megapixel compression/decompression never blocks the UI thread. Because the module is single-threaded (`-fno-pthread`), no `SharedArrayBuffer` or `COOP`/`COEP` headers are required, and multiple files can be processed in parallel across a pool of Workers.

## Low-Level `extern "C"` ABI (`wasm_api.cpp`)

`wasm_api.cpp` exposes flat C functions (`pjg_wasm_alloc`, `pjg_wasm_free`, `pjg_wasm_probe_magic`, `pjg_wasm_convert`, `pjg_wasm_last_error`, `pjg_wasm_version`) without Emscripten-specific `Embind`/RTTI dependencies, so the same C++ shim also compiles cleanly as a standalone WASI reactor (`wasi-sdk >= 25`, `-mexec-model=reactor`) if embedding in non-JS Wasm runtimes (`wasmtime`, `wazero`).
