// Opens demo/index.html in headless Chrome (Playwright), cycles through shapes,
// saves screenshots to reports/ and prints console errors. Every shape gets the page
// at its starting view (reports/demo-<shape>.png) and a sheet of the six standard
// views, front / back / left / right / top / bottom (reports/demo-<shape>-views.png).
// Usage: node tools/demo_check.mjs [shape ...] [pick:<shape> ...]
//   (serves the repo on a local port while it runs)
import { chromium } from '/opt/npm-tools/node_modules/playwright/index.mjs';
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { extname, join } from 'node:path';

const root = new URL('..', import.meta.url).pathname;
const types = { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.json': 'application/json', '.wasm': 'application/wasm' };
const srv = createServer(async (q, r) => {
  try { const b = await readFile(join(root, decodeURIComponent(q.url.split('?')[0]))); r.writeHead(200, { 'content-type': types[extname(q.url)] || 'application/octet-stream' }); r.end(b); }
  catch { r.writeHead(404); r.end(); }
}).listen(8765, '127.0.0.1');
const browser = await chromium.launch({ executablePath: '/usr/bin/google-chrome' });
const page = await browser.newPage({ viewport: { width: 1100, height: 700 } });
const errors = [];
page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
page.on('pageerror', e => errors.push(String(e)));
await page.goto('http://127.0.0.1:8765/demo/index.html');
await page.waitForFunction(() => window.demoReady === true, null, { timeout: 20000 });
// the six standard views of the current shape on one sheet
const SIX = [['front', 'Front (-Y, X right, Z up)'], ['back', 'Back (+Y)'], ['left', 'Left (-X)'], ['right', 'Right (+X)'], ['top', 'Top (+Z, X right, Y up)'], ['bottom', 'Bottom (-Z)']];
async function viewSheet(shape) {
  const shots = [];
  for (const [v, label] of SIX) {
    const url = await page.evaluate((x) => window.viewImage(x), v);
    if (!url) throw new Error(`no view ${v}`);
    shots.push([label, url.slice(url.indexOf(',') + 1)]);
  }
  await page.evaluate(() => window.setView('iso'));
  const sheet = await browser.newPage({ viewport: { width: 1500, height: 760 } });
  await sheet.setContent(`<body style="margin:0;font:13px system-ui;background:#fff">
    <div style="padding:6px 10px;font-weight:600">${shape}: six standard views</div>
    <div style="display:grid;grid-template-columns:repeat(3,1fr);gap:6px;padding:0 6px 6px">
    ${shots.map(([l, b]) => `<figure style="margin:0;border:1px solid #ccc"><figcaption style="padding:3px 6px;background:#f2f2f2">${l}</figcaption><img style="width:100%;display:block" src="data:image/png;base64,${b}"></figure>`).join('')}
    </div></body>`);
  await sheet.waitForTimeout(100);
  await sheet.screenshot({ path: `${root}reports/demo-${shape}-views.png`, fullPage: true });
  await sheet.close();
}
// the standard views put the model axes where CAD convention has them (Z up; front
// looks along +Y with X right; top looks down with Y up): checked once per run
{
  const want = { front: [[1, 0, 0], [0, 0, 1], [0, -1, 0]], back: [[-1, 0, 0], [0, 0, 1], [0, 1, 0]], left: [[0, -1, 0], [0, 0, 1], [-1, 0, 0]], right: [[0, 1, 0], [0, 0, 1], [1, 0, 0]], top: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], bottom: [[1, 0, 0], [0, -1, 0], [0, 0, -1]] };
  for (const [v, w] of Object.entries(want)) {
    const b = await page.evaluate((x) => { window.setView(x); return window.viewBasis(); }, v);
    const err = Math.max(...b.flat().map((x, i) => Math.abs(x - w.flat()[i])));
    console.log(`view ${v}: screen right ${JSON.stringify(b[0].map((x) => +x.toFixed(6)))} up ${JSON.stringify(b[1].map((x) => +x.toFixed(6)))} toward viewer ${JSON.stringify(b[2].map((x) => +x.toFixed(6)))} ${err < 1e-9 ? 'PASS' : 'FAIL'}`);
    if (!(err < 1e-9)) errors.push(`view ${v} has the wrong axes`);
  }
}
// no shapes named: every scene of the demo
const named = process.argv.slice(2).filter((x) => !x.startsWith('pick:'));
const all = await page.$$eval('#shape option', (os) => os.filter((o) => !o.disabled).map((o) => o.value));
for (const shape of (named.length ? named : process.argv.slice(2).length ? [] : all)) {
  await page.selectOption('#shape', shape);
  await page.waitForTimeout(300);
  await page.screenshot({ path: `${root}reports/demo-${shape}.png` });
  console.log(`${shape}: ${(await page.$eval('#info', t => t.innerText)).replace(/\n/g, ' | ')}`);
  await viewSheet(shape);
}
// picking: click the middle of the canvas on a scene given as pick:<scene>
for (const a of process.argv.slice(2).filter((x) => x.startsWith('pick:'))) {
  const shape = a.slice(5);
  await page.selectOption('#shape', shape);
  await page.waitForTimeout(300);
  const box = await (await page.$('#c')).boundingBox();
  await page.mouse.click(box.x + box.width * 0.5, box.y + box.height * 0.45);
  await page.waitForTimeout(200);
  await page.screenshot({ path: `${root}reports/demo-pick-${shape}.png` });
  console.log(`pick ${shape}: ${(await page.$eval('#pick', t => t.innerText)).replace(/\n/g, ' | ')}`);
}
console.log(errors.length ? 'ERRORS:\n' + errors.join('\n') : 'no console errors');
await browser.close();
srv.close();
