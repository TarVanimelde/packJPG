import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import zlib from 'node:zlib';

import { initPackJPG } from './index.mjs';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, '../..');

function sha256Hex(bytes) {
	return crypto.createHash('sha256').update(bytes).digest('hex');
}

function bytesEqual(a, b) {
	if (a.byteLength !== b.byteLength) return false;
	return Buffer.compare(a, b) === 0;
}

function makeLargeSolidGrayscaleJpeg(widthPx, heightPx) {
	// Minimal valid baseline grayscale JPEG whose decoded colldata exceeds 16 MiB initial Wasm memory
	// so ALLOW_MEMORY_GROWTH=1 detaches and re-binds HEAPU8 during pjg_wasm_convert!
	const out = [];
	const push16 = (v) => {
		out.push((v >> 8) & 0xff, v & 0xff);
	};
	// SOI
	out.push(0xff, 0xd8);
	// DQT (table 0, all 8s)
	out.push(0xff, 0xdb);
	push16(67);
	out.push(0x00);
	for (let i = 0; i < 64; i++) out.push(8);
	// SOF0 (8-bit, 1 component, 1x1 sampling)
	out.push(0xff, 0xc0);
	push16(11);
	out.push(8);
	push16(heightPx);
	push16(widthPx);
	out.push(1, 1, 0x11, 0);
	// Minimal DHT: DC table 0 has single symbol 0x00 (code '0', 1 bit); AC table 0 has single symbol 0x00 EOB (code '0', 1 bit)
	for (const tcTh of [0x00, 0x10]) {
		out.push(0xff, 0xc4);
		push16(20);
		out.push(tcTh);
		out.push(1);
		for (let i = 1; i < 16; i++) out.push(0);
		out.push(0x00);
	}
	// SOS
	out.push(0xff, 0xda);
	push16(8);
	out.push(1, 1, 0x00, 0, 63, 0);

	// Each 8x8 block encodes DC diff=0 ('0') + AC EOB ('0') = 2 zero bits -> 4 blocks per 0x00 byte!
	const blocks = Math.ceil(widthPx / 8) * Math.ceil(heightPx / 8);
	const totalBits = blocks * 2;
	const fullBytes = Math.floor(totalBits / 8);
	const remBits = totalBits % 8;
	const scanBytes = new Uint8Array(fullBytes + (remBits > 0 ? 1 : 0));
	if (remBits > 0) {
		scanBytes[fullBytes] = (1 << (8 - remBits)) - 1; // 1-bit padding
	}

	const header = Uint8Array.from(out);
	const eoi = Uint8Array.of(0xff, 0xd9);
	const jpg = new Uint8Array(header.length + scanBytes.length + eoi.length);
	jpg.set(header, 0);
	jpg.set(scanBytes, header.length);
	jpg.set(eoi, header.length + scanBytes.length);
	return jpg;
}

async function main() {
	const pjg = await initPackJPG();
	const ver = pjg.version();
	assert.match(ver, /^packJPG v2\.5[a-z]$/);
	console.log(`[1/6] Initialized ${ver} (Wasm module loaded)`);

	const corpusPath = path.join(repoRoot, 'tests', 'golden_corpus.json');
	const corpus = JSON.parse(fs.readFileSync(corpusPath, 'utf8'));

	// 1. Golden SHA-256 & byte-for-byte round-trip across all 10 corpus JPEGs
	console.log('[2/6] Verifying golden bitstream SHA-256 & round-trip parity...');
	for (const [name, entry] of Object.entries(corpus.cases).sort(([a], [b]) => a.localeCompare(b))) {
		const jpgBytes = new Uint8Array(zlib.inflateSync(Buffer.from(entry.jpg_zb64, 'base64')));
		assert.equal(pjg.probeFormat(jpgBytes), 'jpg');

		const pjgBytes = pjg.compress(jpgBytes);
		assert.equal(pjg.probeFormat(pjgBytes), 'pjg');
		assert.equal(
			sha256Hex(pjgBytes),
			entry.pjg_sha256,
			`SHA-256 mismatch on ${name}`
		);

		// Also test subarray view with non-zero byteOffset + ArrayBuffer input
		const padded = new Uint8Array(pjgBytes.byteLength + 16);
		padded.set(pjgBytes, 7);
		const subView = padded.subarray(7, 7 + pjgBytes.byteLength);
		const rtJpg = pjg.decompress(subView);
		assert.ok(bytesEqual(rtJpg, jpgBytes), `Round-trip mismatch on ${name}`);

		const viaConvert = pjg.convert(jpgBytes.buffer.slice(0));
		assert.ok(bytesEqual(viaConvert, pjgBytes), `convert(ArrayBuffer) mismatch on ${name}`);
		console.log(`  [PASS] ${name} (${jpgBytes.byteLength}B -> ${pjgBytes.byteLength}B)`);
	}

	// 2. Metadata discard (-d / discardMeta: true) golden check
	console.log('[3/6] Verifying discardMeta (-d) golden SHA-256 & header rebuild...');
	{
		const metaJpg = new Uint8Array(
			zlib.inflateSync(Buffer.from(corpus.cases.metadata_and_trailing_garbage.jpg_zb64, 'base64'))
		);
		const dPjg = pjg.compress(metaJpg, { discardMeta: true });
		assert.equal(sha256Hex(dPjg), corpus.discard_meta_pjg_sha256);

		const rebuiltJpg = pjg.decompress(dPjg);
		assert.equal(rebuiltJpg[0], 0xff);
		assert.equal(rebuiltJpg[1], 0xd8);
		const rebuiltText = Buffer.from(rebuiltJpg).toString('latin1');
		assert.ok(!rebuiltText.includes('Exif') && !rebuiltText.includes('JFIF'));
		assert.ok(rebuiltText.includes('TRAILING_GARBAGE_BYTES_0123456789'));
		console.log('  [PASS] discardMeta golden SHA-256 & Exif/JFIF removal');
	}

	// 3. Error handling, errTol validation, and Wasm-EH exception recovery
	console.log('[4/6] Verifying malformed stream rejection & Wasm exception recovery...');
	{
		assert.equal(pjg.probeFormat(new Uint8Array([0x00])), 'unknown');
		assert.throws(() => pjg.convert('not bytes'), TypeError);
		assert.throws(() => pjg.convert(new Uint8Array([0xff, 0xd8]), { errTol: 3 }), RangeError);

		const sampleJpg = new Uint8Array(
			zlib.inflateSync(Buffer.from(corpus.cases.gray_15x17.jpg_zb64, 'base64'))
		);
		const samplePjg = pjg.compress(sampleJpg);

		// Wrong directional helper guards
		assert.throws(() => pjg.compress(samplePjg), /JPEG input stream/);
		assert.throws(() => pjg.decompress(sampleJpg), /PJG input stream/);

		// Empty / unknown / truncated JPEG / truncated PJG (triggers C++ throw std::runtime_error inside aricoder)
		for (const bad of [
			new Uint8Array(0),
			new Uint8Array([0x12, 0x34, 0x56]),
			sampleJpg.subarray(0, 19),
			samplePjg.subarray(0, 6),
			samplePjg.subarray(0, Math.floor(samplePjg.byteLength / 2)),
		]) {
			assert.throws(() => pjg.convert(bad), Error);
		}

		// Verify errTol=1 vs errTol=2 on JPEG with surplus scan byte before EOI (errorlevel = 1 warning)
		const warnJpg = new Uint8Array(sampleJpg.byteLength + 1);
		warnJpg.set(sampleJpg.subarray(0, sampleJpg.byteLength - 2), 0);
		warnJpg[sampleJpg.byteLength - 2] = 0x00;
		warnJpg[sampleJpg.byteLength - 1] = 0xff;
		warnJpg[sampleJpg.byteLength] = 0xd9;
		assert.throws(() => pjg.compress(warnJpg, { errTol: 1 }), /scan data boundary mismatch|surplus data/);
		const warnPjg = pjg.compress(warnJpg, { errTol: 2 });
		assert.equal(pjg.probeFormat(warnPjg), 'pjg');

		// Verify the exact same Wasm instance remains healthy after multiple C++ exceptions
		const checkAfterErr = pjg.compress(sampleJpg);
		assert.ok(bytesEqual(checkAfterErr, samplePjg));
		console.log('  [PASS] Wasm-EH recovery, errTol=1/2 semantics, and instance reuse');
	}

	// 4. Linear memory growth (>16 MiB initial heap) + 200-iteration zero-leak soak
	console.log('[5/6] Verifying ALLOW_MEMORY_GROWTH (>16 MiB) & 200-run heap stability...');
	{
		const heapBeforeGrowth = pjg._module.HEAPU8.byteLength;
		// 4096 x 2560 grayscale = 163,840 blocks -> 64 * 163,840 * 2B = ~20.97 MB colldata (> 16 MB initial!)
		const bigJpg = makeLargeSolidGrayscaleJpeg(4096, 2560);
		const bigPjg = pjg.compress(bigJpg);
		const heapAfterGrowth = pjg._module.HEAPU8.byteLength;
		assert.ok(
			heapAfterGrowth > heapBeforeGrowth,
			`Expected heap growth: ${heapBeforeGrowth} -> ${heapAfterGrowth}`
		);
		const bigRt = pjg.decompress(bigPjg);
		assert.ok(bytesEqual(bigRt, bigJpg), 'Large heap-growth JPEG round-trip mismatch');

		const sampleJpg = new Uint8Array(
			zlib.inflateSync(Buffer.from(corpus.cases.ycbcr_420_32x24.jpg_zb64, 'base64'))
		);
		const steadyHeap = pjg._module.HEAPU8.byteLength;
		for (let i = 0; i < 200; i++) {
			const c = pjg.compress(sampleJpg);
			const d = pjg.decompress(c);
			assert.equal(d.byteLength, sampleJpg.byteLength);
		}
		assert.equal(
			pjg._module.HEAPU8.byteLength,
			steadyHeap,
			'Wasm linear memory grew unexpectedly across 200 round-trips'
		);
		console.log(
			`  [PASS] Heap grew cleanly (${(heapBeforeGrowth / 1048576).toFixed(1)} MiB -> ${(heapAfterGrowth / 1048576).toFixed(1)} MiB) and stayed constant across 200 runs`
		);
	}

	// 5. Browser demo page & Worker ES module syntax + DOM ID wiring check
	console.log('[6/6] Verifying interactive browser demo files & Worker syntax...');
	{
		const { execFileSync } = await import('node:child_process');
		for (const rel of ['index.html', 'demo.css', 'demo.mjs', 'worker.mjs']) {
			const full = path.join(__dirname, rel);
			assert.ok(fs.existsSync(full) && fs.statSync(full).size > 0, `Missing demo asset: ${rel}`);
		}
		for (const jsFile of ['demo.mjs', 'worker.mjs']) {
			execFileSync(process.execPath, ['--check', path.join(__dirname, jsFile)]);
		}
		const htmlText = fs.readFileSync(path.join(__dirname, 'index.html'), 'utf8');
		const demoText = fs.readFileSync(path.join(__dirname, 'demo.mjs'), 'utf8');
		const idMatches = [...demoText.matchAll(/getElementById\('([^']+)'\)/g)].map((m) => m[1]);
		assert.ok(idMatches.length >= 10, 'Expected DOM ID bindings in demo.mjs');
		for (const domId of idMatches) {
			assert.ok(
				htmlText.includes(`id="${domId}"`),
				`DOM id="${domId}" referenced in demo.mjs not found in index.html`
			);
		}
		console.log(`  [PASS] index.html, demo.css, demo.mjs, and worker.mjs verified (${idMatches.length} DOM bindings)`);
	}

	const wasmSize = fs.statSync(path.join(__dirname, 'packjpg.wasm')).size;
	const jsSize = fs.statSync(path.join(__dirname, 'packjpg.js')).size;
	const wasmGz = zlib.gzipSync(fs.readFileSync(path.join(__dirname, 'packjpg.wasm'))).byteLength;
	console.log(
		`\nAll WebAssembly tests passed! (packjpg.wasm: ${(wasmSize / 1024).toFixed(1)} KiB raw / ${(wasmGz / 1024).toFixed(1)} KiB gzip, packjpg.js: ${(jsSize / 1024).toFixed(1)} KiB)`
	);
}

main().catch((err) => {
	console.error(err);
	process.exitCode = 1;
});
