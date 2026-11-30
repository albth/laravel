// usage: node frames.js <outdir> <fps> <seconds> [probe_times_csv]
const { chromium } = require('playwright');
const fs = require('fs');
(async () => {
  const [mode, out, fps, T, only] = process.argv.slice(2);
  fs.mkdirSync(out, { recursive: true });
  const b = await chromium.launch({
    executablePath: '/opt/pw-browsers/chromium',
    args: ['--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader',
           '--ignore-gpu-blocklist'],
  });
  const p = await b.newPage({ viewport: { width: 1920, height: 1080 } });
  p.on('console', m => { if (m.type() === 'error') console.log('PAGE', m.text()); });
  p.on('pageerror', e => console.log('PAGEERR', e.message));
  await p.goto('http://localhost:8799/movie.html?mode=' + mode);
  await p.waitForFunction(() => window.READY === true, { timeout: 180000 });
  const times = only ? only.split(',').map(Number)
                     : [...Array(Math.round(T * fps)).keys()].map(i => i / fps);
  let k = 0; const t0 = Date.now();
  for (const t of times) {
    await p.evaluate(tt => window.renderAt(tt), t);
    const name = only ? `probe_${t}.png` : `f${String(k).padStart(5, '0')}.png`;
    await p.screenshot({ path: `${out}/${name}` });
    k++;
    if (k % 60 === 0) console.log(k, '/', times.length,
      ((Date.now() - t0) / 1000).toFixed(0) + 's');
  }
  await b.close();
  console.log('done', k, 'frames in', ((Date.now() - t0) / 1000).toFixed(0) + 's');
})();
