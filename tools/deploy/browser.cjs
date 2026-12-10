const { chromium } = require('playwright');
(async () => { const b = await chromium.launch(); const p = await b.newPage(); const errs = []; p.on('console', m => m.type() === 'error' && errs.push(m.text()));
await p.goto('http://localhost:8765/index.html'); await p.waitForFunction(() => document.getElementById('o').textContent !== 'loading', null, { timeout: 20000 });
console.log(await p.textContent('#o'), errs); await b.close(); })().catch(e => { console.error('FAIL', e.message); process.exit(1); });
