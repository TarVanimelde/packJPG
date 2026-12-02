# packJPG WebAssembly (`contrib/wasm`)

Portable, in-memory WebAssembly build of `packJPG` producing **100% bit-identical `.pjg` and `.jpg` bitstreams** across Browser, Web Worker, Node.js, Deno, and Bun.

## Building & Testing

Requires the [Emscripten SDK (`em++`)](https://emscripten.org/docs/getting_started/downloads.html) and Node.js `>= 18`:

```bash
make -C contrib/wasm all test -j4
```

Compiled outputs (`packjpg.wasm` and `packjpg.js`) use:
- `-DPJG_MEMORY_ONLY` + `-sFILESYSTEM=0` (pure in-memory codec, zero POSIX virtual-FS bloat)
- `-msimd128` (128-bit Wasm SIMD auto-vectorization)
- `-fwasm-exceptions` (native WebAssembly Exception Handling)
- `-sALLOW_MEMORY_GROWTH=1` (`16 MiB` initial, up to `1 GiB` for high-megapixel JPEGs)

## Interactive Drag-and-Drop Browser Demo (`index.html`)

After building `packjpg.wasm` + `packjpg.js` (`make -C contrib/wasm all`), serve `contrib/wasm/` over HTTP:

```bash
python3 -m http.server 8000 -d contrib/wasm
```

Then open `http://localhost:8000` in your browser to:
- Drag-and-drop, browse, or paste `.jpg` / `.pjg` files (single or batch) for local Web Worker conversion (`worker.mjs`)
- Click **Try Sample Photo** to generate a sample JPEG in-browser and verify `.jpg` ⇄ `.pjg` round-trip compression with one click
- Toggle **Verify bit-exact round-trip**, **Discard metadata (`-d`)**, and **Tolerate warnings (`errTol=2`)**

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

## Low-Level `extern "C"` ABI (`wasm_api.cpp`)

`wasm_api.cpp` exposes flat C functions (`pjg_wasm_alloc`, `pjg_wasm_free`, `pjg_wasm_probe_magic`, `pjg_wasm_convert`, `pjg_wasm_last_error`, `pjg_wasm_version`) without Emscripten-specific `Embind`/RTTI dependencies, so the same C++ shim also compiles cleanly as a standalone WASI reactor (`wasi-sdk >= 25`, `-mexec-model=reactor`) if embedding in non-JS Wasm runtimes (`wasmtime`, `wazero`).
