const statusBadge = document.getElementById('engine-status');
const alertBanner = document.getElementById('alert-banner');
const dropZone = document.getElementById('drop-zone');
const fileInput = document.getElementById('file-input');
const browseBtn = document.getElementById('browse-btn');
const sampleBtn = document.getElementById('sample-photo-btn');
const optDiscardMeta = document.getElementById('opt-discard-meta');
const optErrTol = document.getElementById('opt-err-tol');
const optVerify = document.getElementById('opt-verify');
const resultsSection = document.getElementById('results-section');
const resultsList = document.getElementById('results-list');
const batchTotals = document.getElementById('batch-totals');
const downloadAllBtn = document.getElementById('download-all-btn');
const clearQueueBtn = document.getElementById('clear-queue-btn');
const themeToggleBtn = document.getElementById('theme-toggle-btn');

let nextJobId = 1;
const pendingJobs = new Map();
const completedItems = [];
const activeObjectUrls = [];
let worker = null;

function formatBytes(n) {
	if (n < 1024) return `${n} B`;
	if (n < 1048576) return `${(n / 1024).toFixed(1)} KiB`;
	return `${(n / 1048576).toFixed(2)} MiB`;
}

function swapExtension(name, targetExt) {
	const base = name.replace(/\.(jpe?g|pjg)$/i, '');
	return `${base || 'image'}.${targetExt}`;
}

function showBanner(htmlMsg) {
	alertBanner.innerHTML = htmlMsg;
	alertBanner.hidden = false;
}

function initThemeToggle() {
	const saved = localStorage.getItem('packjpg-demo-theme');
	if (saved === 'light' || saved === 'dark') {
		document.documentElement.setAttribute('data-theme', saved);
	}
	themeToggleBtn.addEventListener('click', () => {
		const current = document.documentElement.getAttribute('data-theme');
		const prefersDark = window.matchMedia('(prefers-color-scheme: dark)').matches;
		const isDark = current ? current === 'dark' : prefersDark;
		const next = isDark ? 'light' : 'dark';
		document.documentElement.setAttribute('data-theme', next);
		localStorage.setItem('packjpg-demo-theme', next);
	});
}

function bootWorker() {
	if (window.location.protocol === 'file:') {
		statusBadge.textContent = 'HTTP required';
		statusBadge.dataset.ready = 'error';
		showBanner(
			'Browsers block ES module Workers and <code>.wasm</code> fetches over <code>file://</code>. ' +
				'Serve this folder over HTTP: <code>python3 -m http.server 8000 -d contrib/wasm</code>'
		);
		return;
	}

	try {
		worker = new Worker(new URL('./worker.mjs', import.meta.url), { type: 'module' });
	} catch (err) {
		statusBadge.textContent = 'Worker unavailable';
		statusBadge.dataset.ready = 'error';
		showBanner(`Failed to start WebAssembly Worker: ${err.message}`);
		return;
	}

	worker.addEventListener('message', (ev) => {
		const msg = ev.data || {};
		if (msg.type === 'ready') {
			statusBadge.textContent = `${msg.version} · Wasm Ready`;
			statusBadge.dataset.ready = 'true';
			alertBanner.hidden = true;
			return;
		}
		if (msg.type === 'init-error') {
			statusBadge.textContent = 'Build missing';
			statusBadge.dataset.ready = 'error';
			showBanner(
				'Could not load <code>packjpg.js</code> / <code>packjpg.wasm</code>. ' +
					'Compile the module first with <code>make -C contrib/wasm all</code>.'
			);
			return;
		}
		if (msg.type === 'result') {
			const job = pendingJobs.get(msg.id);
			if (!job) return;
			pendingJobs.delete(msg.id);
			if (msg.ok) {
				job.resolve(msg);
			} else {
				job.reject(new Error(msg.error || 'Conversion failed'));
			}
		}
	});

	worker.addEventListener('error', () => {
		statusBadge.textContent = 'Wasm load failed';
		statusBadge.dataset.ready = 'error';
		showBanner(
			'Unable to load <code>packjpg.js</code> or <code>packjpg.wasm</code>. ' +
				'Run <code>make -C contrib/wasm all</code> before opening this page.'
		);
	});
}

function runWorkerJob(bytes, options) {
	if (!worker) {
		return Promise.reject(new Error('WebAssembly Worker is not running'));
	}
	const id = nextJobId++;
	const copy = bytes.slice().buffer;
	return new Promise((resolve, reject) => {
		pendingJobs.set(id, { resolve, reject });
		worker.postMessage({ id, buffer: copy, options }, [copy]);
	});
}

function updateBatchSummary() {
	if (completedItems.length === 0) {
		batchTotals.textContent = 'Processing...';
		downloadAllBtn.disabled = true;
		return;
	}
	let totalIn = 0;
	let totalOut = 0;
	let totalMs = 0;
	for (const it of completedItems) {
		totalIn += it.inBytes;
		totalOut += it.outBytes;
		totalMs += it.elapsedMs;
	}
	const ratio = totalIn > 0 ? ((totalOut / totalIn) * 100).toFixed(1) : '0.0';
	batchTotals.textContent = `${completedItems.length} file${completedItems.length === 1 ? '' : 's'} · ${formatBytes(totalIn)} → ${formatBytes(totalOut)} (${ratio}%) · ${totalMs.toFixed(1)} ms`;
	downloadAllBtn.disabled = completedItems.length < 2;
}

function triggerDownload(url, filename) {
	const a = document.createElement('a');
	a.href = url;
	a.download = filename;
	document.body.appendChild(a);
	a.click();
	a.remove();
}

async function processBuffer(filename, inputBytes) {
	resultsSection.hidden = false;

	const row = document.createElement('article');
	row.className = 'result-item';
	row.innerHTML = `
		<div class="thumb-frame"><span>…</span></div>
		<div class="item-meta">
			<div class="item-title-row">
				<span class="item-filename"></span>
				<span class="dir-tag">Working…</span>
			</div>
			<div class="item-metrics"><span>${formatBytes(inputBytes.byteLength)}</span></div>
		</div>
		<div class="item-actions"></div>
	`;
	row.querySelector('.item-filename').textContent = filename;
	resultsList.prepend(row);
	updateBatchSummary();

	const options = {
		discardMeta: optDiscardMeta.checked,
		errTol: optErrTol.checked ? 2 : 1,
		verify: optVerify.checked,
	};

	try {
		const res = await runWorkerJob(inputBytes, options);
		const outBytes = new Uint8Array(res.outBuffer);
		const outName = swapExtension(filename, res.outFormat);
		const outMime = res.outFormat === 'jpg' ? 'image/jpeg' : 'application/octet-stream';
		const outBlob = new Blob([outBytes], { type: outMime });
		const outUrl = URL.createObjectURL(outBlob);
		activeObjectUrls.push(outUrl);

		const jpgPreviewBytes = res.inFormat === 'jpg' ? inputBytes : outBytes;
		const previewUrl = URL.createObjectURL(new Blob([jpgPreviewBytes], { type: 'image/jpeg' }));
		activeObjectUrls.push(previewUrl);

		const thumb = row.querySelector('.thumb-frame');
		thumb.innerHTML = '';
		const img = document.createElement('img');
		img.src = previewUrl;
		img.alt = filename;
		thumb.appendChild(img);

		const dirTag = row.querySelector('.dir-tag');
		dirTag.textContent = res.inFormat === 'jpg' ? 'JPG → PJG' : 'PJG → JPG';

		if (res.verified !== null) {
			const vTag = document.createElement('span');
			vTag.className = 'verify-tag';
			vTag.dataset.state = res.verified ? 'ok' : 'err';
			vTag.textContent = `✓ ${res.verifyNote}`;
			row.querySelector('.item-title-row').appendChild(vTag);
		}

		const deltaPct = res.inBytes > 0 ? ((outBytes.byteLength - res.inBytes) / res.inBytes) * 100 : 0;
		const deltaStr =
			res.inFormat === 'jpg'
				? `${deltaPct <= 0 ? '' : '+'}${deltaPct.toFixed(2)}% (${((outBytes.byteLength / res.inBytes) * 100).toFixed(2)}%)`
				: `Restored +${deltaPct.toFixed(1)}%`;
		const mbps = res.elapsedMs > 0 ? (res.inBytes / 1048576 / (res.elapsedMs / 1000)).toFixed(2) : '—';

		const metrics = row.querySelector('.item-metrics');
		metrics.innerHTML = `
			<span>${formatBytes(res.inBytes)} → <strong>${formatBytes(outBytes.byteLength)}</strong></span>
			<span class="metric-delta">${deltaStr}</span>
			<span>${res.elapsedMs.toFixed(1)} ms (${mbps} MiB/s)</span>
			${res.sha12 ? `<span>sha256:${res.sha12}…</span>` : ''}
		`;

		const actions = row.querySelector('.item-actions');
		const flipBtn = document.createElement('button');
		flipBtn.type = 'button';
		flipBtn.className = 'btn btn-sm';
		flipBtn.textContent = res.outFormat === 'pjg' ? 'Unpack .pjg' : 'Repack .jpg';
		flipBtn.title = 'Feed this output back through packJPG in the reverse direction';
		flipBtn.addEventListener('click', () => {
			processBuffer(outName, outBytes);
		});

		const dlBtn = document.createElement('button');
		dlBtn.type = 'button';
		dlBtn.className = 'btn btn-primary btn-sm';
		dlBtn.textContent = `Save .${res.outFormat}`;
		dlBtn.addEventListener('click', () => triggerDownload(outUrl, outName));

		actions.append(flipBtn, dlBtn);

		completedItems.push({
			outName,
			outUrl,
			inBytes: res.inBytes,
			outBytes: outBytes.byteLength,
			elapsedMs: res.elapsedMs,
		});
		updateBatchSummary();
	} catch (err) {
		row.querySelector('.thumb-frame').textContent = 'ERR';
		const dirTag = row.querySelector('.dir-tag');
		dirTag.textContent = 'Failed';
		const errEl = document.createElement('div');
		errEl.className = 'item-error';
		errEl.textContent = err.message;
		row.querySelector('.item-meta').appendChild(errEl);
		updateBatchSummary();
	}
}

async function handleFiles(fileList) {
	const files = Array.from(fileList || []);
	for (const file of files) {
		const buf = await file.arrayBuffer();
		await processBuffer(file.name, new Uint8Array(buf));
	}
}

function buildSamplePhotoBlob() {
	const w = 960;
	const h = 640;
	const canvas = document.createElement('canvas');
	canvas.width = w;
	canvas.height = h;
	const ctx = canvas.getContext('2d');

	// Warm dusk sky gradient
	const sky = ctx.createLinearGradient(0, 0, 0, h * 0.68);
	sky.addColorStop(0.0, '#1c2536');
	sky.addColorStop(0.45, '#594157');
	sky.addColorStop(0.82, '#c86d51');
	sky.addColorStop(1.0, '#f2b880');
	ctx.fillStyle = sky;
	ctx.fillRect(0, 0, w, h);

	// Low sun glow
	const sun = ctx.createRadialGradient(w * 0.68, h * 0.48, 8, w * 0.68, h * 0.48, 220);
	sun.addColorStop(0.0, 'rgba(255, 244, 214, 0.96)');
	sun.addColorStop(0.35, 'rgba(246, 178, 107, 0.45)');
	sun.addColorStop(1.0, 'rgba(246, 178, 107, 0)');
	ctx.fillStyle = sun;
	ctx.fillRect(0, 0, w, h);

	// Layered alpine ridges
	const ridges = [
		{ baseY: h * 0.52, amp: 68, seed: 1.2, color: '#3b3346' },
		{ baseY: h * 0.6, amp: 52, seed: 2.7, color: '#292433' },
		{ baseY: h * 0.68, amp: 36, seed: 4.4, color: '#191822' },
	];
	for (const r of ridges) {
		ctx.beginPath();
		ctx.moveTo(0, h);
		for (let x = 0; x <= w; x += 6) {
			const nx = x / w;
			const y =
				r.baseY -
				Math.sin(nx * 5.2 + r.seed) * r.amp * 0.6 -
				Math.cos(nx * 13.7 + r.seed * 1.9) * r.amp * 0.28 -
				Math.sin(nx * 29.1 + r.seed * 0.7) * r.amp * 0.12;
			ctx.lineTo(x, y);
		}
		ctx.lineTo(w, h);
		ctx.closePath();
		ctx.fillStyle = r.color;
		ctx.fill();
	}

	// Calm lake reflection below horizon
	const horizon = Math.floor(h * 0.72);
	const lake = ctx.createLinearGradient(0, horizon, 0, h);
	lake.addColorStop(0, '#3a2b37');
	lake.addColorStop(0.5, '#23202b');
	lake.addColorStop(1, '#12131a');
	ctx.fillStyle = lake;
	ctx.fillRect(0, horizon, w, h - horizon);

	ctx.fillStyle = 'rgba(248, 196, 132, 0.18)';
	for (let y = horizon + 4; y < h; y += 5) {
		const spread = 90 + (y - horizon) * 0.55;
		const jitter = Math.sin(y * 0.7) * 14;
		ctx.fillRect(w * 0.68 - spread * 0.5 + jitter, y, spread, 2);
	}

	// Subtle photographic grain for realistic high-frequency AC DCT detail
	const imgData = ctx.getImageData(0, 0, w, h);
	const px = imgData.data;
	let rng = 0x9e3779b9;
	for (let i = 0; i < px.length; i += 4) {
		rng ^= rng << 13;
		rng ^= rng >>> 17;
		rng ^= rng << 5;
		const grain = ((rng & 0xff) - 128) >> 5;
		px[i] = Math.min(255, Math.max(0, px[i] + grain));
		px[i + 1] = Math.min(255, Math.max(0, px[i + 1] + grain));
		px[i + 2] = Math.min(255, Math.max(0, px[i + 2] + grain));
	}
	ctx.putImageData(imgData, 0, 0);

	return new Promise((resolve, reject) => {
		canvas.toBlob(
			(blob) => (blob ? resolve(blob) : reject(new Error('Canvas JPEG export failed'))),
			'image/jpeg',
			0.88
		);
	});
}

// Wire UI listeners
initThemeToggle();
bootWorker();

browseBtn.addEventListener('click', (ev) => {
	ev.stopPropagation();
	fileInput.click();
});

sampleBtn.addEventListener('click', async (ev) => {
	ev.stopPropagation();
	sampleBtn.disabled = true;
	try {
		const blob = await buildSamplePhotoBlob();
		const bytes = new Uint8Array(await blob.arrayBuffer());
		await processBuffer('alpine_dusk_960x640.jpg', bytes);
	} finally {
		sampleBtn.disabled = false;
	}
});

dropZone.addEventListener('click', () => fileInput.click());
dropZone.addEventListener('keydown', (ev) => {
	if (ev.key === 'Enter' || ev.key === ' ') {
		ev.preventDefault();
		fileInput.click();
	}
});

fileInput.addEventListener('change', async () => {
	if (fileInput.files?.length) {
		await handleFiles(fileInput.files);
		fileInput.value = '';
	}
});

let dragDepth = 0;
dropZone.addEventListener('dragenter', (ev) => {
	ev.preventDefault();
	dragDepth++;
	dropZone.classList.add('is-dragover');
});
dropZone.addEventListener('dragover', (ev) => {
	ev.preventDefault();
	if (ev.dataTransfer) {
		ev.dataTransfer.dropEffect = 'copy';
	}
});
dropZone.addEventListener('dragleave', (ev) => {
	ev.preventDefault();
	dragDepth = Math.max(0, dragDepth - 1);
	if (dragDepth === 0) {
		dropZone.classList.remove('is-dragover');
	}
});
dropZone.addEventListener('drop', async (ev) => {
	ev.preventDefault();
	dragDepth = 0;
	dropZone.classList.remove('is-dragover');
	if (ev.dataTransfer?.files?.length) {
		await handleFiles(ev.dataTransfer.files);
	}
});

window.addEventListener('paste', async (ev) => {
	const files = ev.clipboardData?.files;
	if (files?.length) {
		await handleFiles(files);
	}
});

downloadAllBtn.addEventListener('click', () => {
	for (const it of completedItems) {
		triggerDownload(it.outUrl, it.outName);
	}
});

clearQueueBtn.addEventListener('click', () => {
	for (const u of activeObjectUrls.splice(0)) {
		URL.revokeObjectURL(u);
	}
	completedItems.length = 0;
	resultsList.innerHTML = '';
	resultsSection.hidden = true;
});
