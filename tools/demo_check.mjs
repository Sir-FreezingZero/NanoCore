// Opens demo/index.html in headless Chrome (Playwright), cycles through shapes,
// saves screenshots to reports/ and prints console errors.
// Usage: node tools/demo_check.mjs   (serves the repo on a local port while it runs)
import { chromium } from '/opt/npm-tools/node_modules/playwright/index.mjs';
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { extname, join } from 'node:path';

const root = new URL('..', import.meta.url).pathname;
const types = { '.html': 'text/html', '.js': 'text/javascript', '.wasm': 'application/wasm' };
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
for (const shape of (process.argv.slice(2).length ? process.argv.slice(2) : ['sphere', 'vase', 'star', 'plate', 'boxsphere', 'octant', 'lens', 'steinmetz', 'coplanar', 'bracket'])) {
  await page.selectOption('#shape', shape);
  await page.waitForTimeout(300);
  await page.screenshot({ path: `${root}reports/demo-${shape}.png` });
  console.log(`${shape}: ${(await page.$eval('#info', t => t.innerText)).replace(/\n/g, ' | ')}`);
}
console.log(errors.length ? 'ERRORS:\n' + errors.join('\n') : 'no console errors');
await browser.close();
srv.close();
