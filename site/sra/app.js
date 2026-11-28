// The public-data page (site/sra/index.html): search ENA (form) or NCBI SRA (pasted query), choose runs grouped by
// study, add BioSample attributes as sheet columns, and write samples.tsv, download.sh and metadata.tsv. In the desktop
// app the reads can also be downloaded into a chosen folder. Queries go from this browser to ENA and NCBI directly.
// The draft (runs, selection, columns) is kept in localStorage so a reload does not lose the work.
import init, { validate_sheet } from '../pkg-web/qrnamap_wasm.js?v=__BUILD__';
import {
  ENA_SEARCH, ENA_TAXON_SUGGEST, EUTILS, enaQuery, enaRunsQuery, enaSearchBody, ncbiTerm, parseTsv, runFromEna,
  runFromRunInfo, parseRunInfo, mates, biosampleAttributes, usefulAttributes, sampleNames, samplesTsv, metadataTsv, downloadScript,
  byStudy, size, safeValue,
} from './sra.js?v=__BUILD__';
import { isTauri, pickDirectory, startDownload, downloadStatus, cancelDownload } from '../analyze/tauri-bridge.js?v=__BUILD__';

const STORE = 'qrnamap.publicData';
const MAX_RUNS = 5000;
const $ = (id) => document.getElementById(id);
const fmt = (n) => Number(n).toLocaleString('en-US');
const el = (tag, props = {}, children = []) => { const e = Object.assign(document.createElement(tag), props); e.append(...children); return e; };
const showList = (id, messages) => { $(id).replaceChildren(...messages.map((m) => el('li', { textContent: m }))); $(id).hidden = !messages.length; };
const status = (text) => { $('search-status').textContent = text; };

let state = { runs: [], selected: [], chosen: [], attrs: {}, columns: [], nameFrom: 'run', readsDir: '', query: '' };
let selected = new Set();

function save() {
  try { localStorage.setItem(STORE, JSON.stringify({ ...state, selected: [...selected] })); } catch { /* too large or private window */ }
}

// ------------------------------------------------------------------ requests
async function getText(url, init = {}) {
  let last;
  for (let attempt = 0; attempt < 4; attempt++) {
    try {
      const r = await fetch(url, init);
      if (r.status === 429 || r.status >= 500) throw new Error(`HTTP ${r.status}`);
      if (!r.ok) throw Object.assign(new Error(`HTTP ${r.status}: ${(await r.text()).slice(0, 200)}`), { final: true });
      return await r.text();
    } catch (e) {
      last = e;
      if (e.final) break;
      await new Promise((res) => setTimeout(res, 1000 * 2 ** attempt));
    }
  }
  throw last;
}
const enaSearch = (query, limit = 0) => getText(ENA_SEARCH, { method: 'POST', body: enaSearchBody(query, { limit }) }).then(parseTsv);

async function searchEna() {
  const query = enaQuery({
    taxon: $('q-taxon').value, subtaxa: $('q-subtaxa').checked, rnaOnly: $('q-rna').checked, platform: $('q-platform').value,
    layout: $('q-layout').value, study: $('q-study').value, text: $('q-text').value,
  });
  if (!query) throw new Error('Fill in an organism, a study or words to search for.');
  status('Asking ENA…');
  const countText = await getText(`https://www.ebi.ac.uk/ena/portal/api/count?result=read_run&query=${encodeURIComponent(query)}`);
  const count = Number(countText.split('\n')[1]) || 0;
  if (!count) return { runs: [], note: 'ENA has no runs for this search.', query };
  status(`ENA has ${fmt(count)} runs; loading ${count > MAX_RUNS ? `the first ${fmt(MAX_RUNS)}` : 'them'}…`);
  const rows = await enaSearch(query, Math.min(count, MAX_RUNS));
  return { runs: rows.map(runFromEna), note: count > MAX_RUNS ? `Only the first ${fmt(MAX_RUNS)} of ${fmt(count)} runs are listed: narrow the search.` : '', query };
}

async function searchNcbi() {
  const term = ncbiTerm($('ncbi-term').value);
  if (!term) throw new Error('Paste an NCBI SRA query or the address of an NCBI SRA search page.');
  status('Asking NCBI SRA…');
  const es = JSON.parse(await getText(`${EUTILS}/esearch.fcgi?db=sra&retmode=json&usehistory=y&retmax=0&term=${encodeURIComponent(term)}`)).esearchresult;
  if (es.ERROR || es.errorlist?.phrasesnotfound?.length) throw new Error(`NCBI: ${es.ERROR || `not found: ${es.errorlist.phrasesnotfound.join(', ')}`}`);
  const count = Number(es.count) || 0;
  if (!count) return { runs: [], note: 'NCBI SRA has no records for this search.', query: term };
  const info = [];
  for (let start = 0; start < Math.min(count, MAX_RUNS); start += 500) {
    status(`NCBI has ${fmt(count)} SRA records; reading the run list (${fmt(start)})…`);
    info.push(...parseRunInfo(await getText(`${EUTILS}/efetch.fcgi?db=sra&rettype=runinfo&retmode=csv&WebEnv=${es.webenv}&query_key=${es.querykey}&retstart=${start}&retmax=500`)));
    await new Promise((res) => setTimeout(res, 350)); // NCBI: at most 3 requests a second without a key
  }
  const ids = [...new Set(info.map((r) => r.Run).filter(Boolean))];
  const fromEna = new Map();
  for (let i = 0; i < ids.length; i += 200) {
    status(`Getting the files of ${fmt(ids.length)} runs from ENA (${fmt(i)})…`);
    for (const row of await enaSearch(enaRunsQuery(ids.slice(i, i + 200)))) fromEna.set(row.run_accession, runFromEna(row));
  }
  const runs = ids.map((id) => fromEna.get(id) || runFromRunInfo(info.find((r) => r.Run === id)));
  const missing = runs.filter((r) => !r.inEna).length;
  const notes = [];
  if (count > MAX_RUNS) notes.push(`Only the first ${fmt(MAX_RUNS)} of ${fmt(count)} records are read: narrow the search.`);
  if (missing) notes.push(`${fmt(missing)} run(s) are not in ENA yet; the script gets them from NCBI with the SRA tools.`);
  return { runs, note: notes.join(' '), query: term };
}

async function runSearch(fn) {
  showList('search-error', []);
  for (const b of [$('btn-search-ena'), $('btn-search-ncbi')]) b.disabled = true;
  try {
    const { runs, note, query } = await fn();
    state = { ...state, runs, query, chosen: [], attrs: {}, columns: [] };
    selected = new Set();
    status(`${fmt(runs.length)} runs in ${fmt(byStudy(runs).length)} studies. ${note}`);
    $('sra-runs').hidden = runs.length === 0;
    $('sra-samples').hidden = true;
    $('sra-out').hidden = true;
    renderRuns();
    save();
  } catch (e) {
    status('');
    showList('search-error', [`The search failed: ${e.message || e}`]);
  } finally {
    for (const b of [$('btn-search-ena'), $('btn-search-ncbi')]) b.disabled = false;
  }
}

// ------------------------------------------------------------------ step 2: runs
const runBytes = (r) => [mates(r).fastq1, mates(r).fastq2].reduce((n, f) => n + (f?.bytes || 0), 0);
function shownRuns() {
  const words = $('runs-filter').value.trim().toLowerCase().split(/\s+/).filter(Boolean);
  if (!words.length) return state.runs;
  return state.runs.filter((r) => {
    const text = `${r.study} ${r.srp} ${r.studyTitle} ${r.run} ${r.sample} ${r.sampleAlias} ${r.sampleTitle} ${r.experimentTitle} ${r.organism} ${r.strain} ${r.instrument} ${r.layout}`.toLowerCase();
    return words.every((w) => text.includes(w));
  });
}

function renderRuns() {
  const shown = shownRuns();
  $('runs-summary').textContent = `${fmt(state.runs.length)} runs` + (shown.length !== state.runs.length ? `, ${fmt(shown.length)} shown by the filter` : '') + '.';
  const groups = byStudy(shown);
  $('studies').replaceChildren(...groups.map((g) => {
    const all = el('input', { type: 'checkbox', title: 'Select every run of this study' });
    const n = g.runs.filter((r) => selected.has(r.run)).length;
    all.checked = n === g.runs.length; all.indeterminate = n > 0 && n < g.runs.length;
    all.addEventListener('change', () => { for (const r of g.runs) all.checked ? selected.add(r.run) : selected.delete(r.run); renderRuns(); save(); });
    const layouts = [...new Set(g.runs.map((r) => r.layout))].join(', ');
    const link = el('a', { href: `https://www.ebi.ac.uk/ena/browser/view/${g.study}`, textContent: g.study, target: '_blank', rel: 'noopener' });
    const summary = el('summary', {}, [all, ' ', link, g.srp ? ` (${g.srp})` : '', ` · ${fmt(g.runs.length)} runs · ${layouts} · `,
      el('span', { textContent: g.title || '(no study title)' })]);
    all.addEventListener('click', (e) => e.stopPropagation());
    const table = el('table', { className: 'runs-table' });
    table.append(el('tr', {}, ['', 'Run', 'Sample', 'Title', 'Layout', 'Instrument', 'Reads', 'FASTQ'].map((h) => el('th', { textContent: h }))));
    for (const r of g.runs) {
      const box = el('input', { type: 'checkbox', checked: selected.has(r.run), ariaLabel: `Select ${r.run}` });
      box.addEventListener('change', () => { box.checked ? selected.add(r.run) : selected.delete(r.run); renderSelection(); save(); });
      table.append(el('tr', {}, [
        el('td', {}, [box]), el('td', { textContent: r.run }), el('td', { textContent: r.sampleAlias || r.sample }),
        el('td', { textContent: r.sampleTitle || r.experimentTitle }), el('td', { textContent: r.layout }),
        el('td', { textContent: r.instrument }), el('td', { textContent: r.reads ? `${(r.reads / 1e6).toFixed(1)} M` : '' }),
        el('td', { textContent: r.inEna ? size(runBytes(r)) : 'NCBI (SRA tools)' }),
      ]));
    }
    return el('details', { className: 'study', open: groups.length <= 3 }, [summary, el('div', { className: 'table-scroll' }, [table])]);
  }));
  renderSelection();
}

function renderSelection() {
  const runs = state.runs.filter((r) => selected.has(r.run));
  const bytes = runs.reduce((n, r) => n + runBytes(r), 0);
  const studies = new Set(runs.map((r) => r.study)).size;
  const layouts = new Set(runs.map((r) => r.layout));
  $('selection-summary').textContent = runs.length
    ? `${fmt(runs.length)} runs selected from ${fmt(studies)} ${studies === 1 ? 'study' : 'studies'}, ${size(bytes)} of FASTQ.` +
      (layouts.size > 1 ? ' The selection mixes paired-end and single-end runs: single-end samples need a fragment length.' : '') +
      (studies > 1 ? ' Runs from several studies: add a column for the study (batch) to the design.' : '')
    : 'No runs selected.';
  $('btn-to-samples').disabled = runs.length === 0;
}

// ------------------------------------------------------------------ step 3: samples and metadata
async function fetchBiosamples(samples) {
  const need = samples.filter((s) => s && !(s in state.attrs));
  for (let i = 0; i < need.length; i += 100) {
    $('biosample-status').textContent = `Reading the BioSample attributes from NCBI (${fmt(i)} of ${fmt(need.length)})…`;
    const body = new URLSearchParams({ db: 'biosample', retmode: 'xml', id: need.slice(i, i + 100).join(',') });
    try {
      Object.assign(state.attrs, biosampleAttributes(await getText(`${EUTILS}/efetch.fcgi`, { method: 'POST', body })));
    } catch (e) {
      $('biosample-status').textContent = `The BioSample attributes could not be read (${e.message || e}); the columns can be filled in by hand.`;
      return;
    }
    for (const s of need.slice(i, i + 100)) state.attrs[s] ??= {};
    await new Promise((res) => setTimeout(res, 350));
  }
  $('biosample-status').textContent = '';
}

async function toSamples() {
  state.chosen = state.runs.filter((r) => selected.has(r.run)).map((r) => r.run);
  $('sra-samples').hidden = false;
  $('sra-out').hidden = false;
  const runs = chosenRuns();
  await fetchBiosamples([...new Set(runs.map((r) => r.sample))]);
  // Suggested columns: the attributes that differ between the chosen runs; "condition" first when there is none.
  if (!state.columns.length) {
    const useful = usefulAttributes(runs, state.attrs);
    // Design factors first, replicate and batch last.
    const order = ['condition', 'treat', 'genotype', 'strain', 'time', 'temp', 'stress', 'medium', 'growth', 'dose', 'tissue', 'stage', 'batch', 'replicate'];
    const rank = (k) => order.findIndex((w) => k.toLowerCase().includes(w));
    const pick = useful.filter((k) => rank(k) >= 0).sort((a, b) => rank(a) - rank(b)).slice(0, 4);
    state.columns = (pick.length ? pick : ['condition']).map((k) => columnFrom(k, runs));
    if (new Set(runs.map((r) => r.study)).size > 1) state.columns.push(columnFrom('study', runs));
  }
  renderSamples();
  $('sra-samples').scrollIntoView({ behavior: 'smooth', block: 'start' });
  save();
}

const chosenRuns = () => { const by = new Map(state.runs.map((r) => [r.run, r])); return state.chosen.map((id) => by.get(id)).filter(Boolean); };
function columnFrom(key, runs) {
  const values = {};
  for (const r of runs) values[r.run] = safeValue(key === 'study' ? r.study : key === 'condition' ? '' : (state.attrs[r.sample] || {})[key]);
  return { name: key, values };
}

function renderSamples() {
  const runs = chosenRuns();
  const names = sampleNames(runs, state.nameFrom);
  const attrKeys = usefulAttributes(runs, state.attrs);
  const offered = [...new Set([...attrKeys, 'study', ...state.columns.map((c) => c.name)])];
  $('attr-list').replaceChildren(...offered.map((k) => {
    const box = el('input', { type: 'checkbox', checked: state.columns.some((c) => c.name === k) });
    box.addEventListener('change', () => {
      state.columns = box.checked ? [...state.columns, columnFrom(k, runs)] : state.columns.filter((c) => c.name !== k);
      renderSamples(); save();
    });
    return el('label', {}, [box, ` ${k}`]);
  }));
  const table = $('sample-table');
  table.replaceChildren(el('tr', {}, ['Sample', 'Run', 'Title', ...state.columns.map((c) => c.name)].map((h) => el('th', { textContent: h }))));
  runs.forEach((r, i) => {
    table.append(el('tr', {}, [
      el('td', { textContent: names[i] }), el('td', { textContent: r.run }), el('td', { textContent: r.sampleTitle || r.sampleAlias, className: 'small' }),
      ...state.columns.map((c) => {
        const input = el('input', { type: 'text', value: c.values[r.run] ?? '', size: 12, spellcheck: false, ariaLabel: `${c.name} of ${names[i]}` });
        input.addEventListener('input', () => { c.values[r.run] = input.value; renderOut(); save(); });
        return el('td', {}, [input]);
      }),
    ]));
  });
  renderOut();
}

// ------------------------------------------------------------------ step 4: outputs
function outputs() {
  const runs = chosenRuns();
  const names = sampleNames(runs, state.nameFrom);
  return { runs, sheet: samplesTsv(runs, names, state.columns, state.readsDir.trim()) };
}

function renderOut() {
  const { runs, sheet } = outputs();
  $('sheet-preview').textContent = sheet;
  const messages = [];
  const check = JSON.parse(validate_sheet(sheet));
  if (!check.ok) messages.push(...check.errors);
  showList('sheet-check', messages);
  const files = runs.flatMap((r) => [mates(r).fastq1, mates(r).fastq2].filter(Boolean));
  const fasterq = runs.filter((r) => !r.inEna).length;
  $('out-summary').textContent = `${fmt(runs.length)} samples, ${fmt(files.length)} FASTQ files from ENA (${size(files.reduce((n, f) => n + f.bytes, 0))})` +
    (fasterq ? `, ${fmt(fasterq)} run(s) from NCBI with the SRA tools` : '') + '.';
}

function saveFile(name, text, type = 'text/plain') {
  const url = URL.createObjectURL(new Blob([text], { type }));
  el('a', { href: url, download: name }).click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

// ------------------------------------------------------------------ desktop download
let downloadDir = '';
async function pollDownload() {
  const s = await downloadStatus();
  const bar = $('dl-progress');
  bar.hidden = false; bar.max = s.bytes_total || 1; bar.value = s.bytes_done;
  $('dl-status').textContent = s.running
    ? `${fmt(s.files_done)} of ${fmt(s.files_total)} files, ${size(s.bytes_done)} of ${size(s.bytes_total)}: ${s.current}`
    : `${s.cancelled ? 'Stopped' : 'Done'}: ${fmt(s.files_done - s.failed.length - s.skipped.length)} downloaded, ${fmt(s.skipped.length)} already there, ` +
      `${fmt(s.failed.length)} failed${s.failed.length ? ` (${s.failed.join('; ')})` : ''}. Folder: ${s.dir}`;
  $('btn-cancel-download').hidden = !s.running;
  $('btn-download-now').disabled = s.running || !downloadDir;
  if (s.running) setTimeout(pollDownload, 700);
}

// ------------------------------------------------------------------ wiring
function wire() {
  $('search-form').addEventListener('submit', (e) => { e.preventDefault(); runSearch(searchEna); });
  $('btn-search-ncbi').addEventListener('click', () => runSearch(searchNcbi));
  let suggestTimer = 0;
  $('q-taxon').addEventListener('input', () => {
    clearTimeout(suggestTimer);
    const q = $('q-taxon').value.trim();
    if (q.length < 3 || /^\d+$/.test(q)) return;
    suggestTimer = setTimeout(async () => {
      try {
        const list = JSON.parse(await getText(`${ENA_TAXON_SUGGEST}${encodeURIComponent(q)}?limit=10`));
        $('taxon-suggest').replaceChildren(...list.map((t) => el('option', { value: t.taxId, label: t.scientificName })));
      } catch { /* suggestions are optional */ }
    }, 300);
  });
  $('runs-filter').addEventListener('input', renderRuns);
  $('btn-select-shown').addEventListener('click', () => { for (const r of shownRuns()) selected.add(r.run); renderRuns(); save(); });
  $('btn-clear-selection').addEventListener('click', () => { selected.clear(); renderRuns(); save(); });
  $('btn-to-samples').addEventListener('click', toSamples);
  $('name-from').addEventListener('change', () => { state.nameFrom = $('name-from').value; renderSamples(); save(); });
  $('btn-add-col').addEventListener('click', () => {
    const name = $('new-col').value.trim();
    if (!name || state.columns.some((c) => c.name === name)) return;
    state.columns.push(columnFrom(name === 'study' ? 'study' : 'condition', chosenRuns()));
    state.columns[state.columns.length - 1].name = name;
    $('new-col').value = '';
    renderSamples(); save();
  });
  $('reads-dir').addEventListener('input', () => { state.readsDir = $('reads-dir').value; renderOut(); save(); });
  $('dl-sheet').addEventListener('click', () => saveFile('samples.tsv', outputs().sheet, 'text/tab-separated-values'));
  $('dl-script').addEventListener('click', () => saveFile('download.sh', downloadScript(chosenRuns(), { title: state.query ? `Search: ${state.query}` : undefined }), 'text/x-shellscript'));
  $('dl-meta').addEventListener('click', () => saveFile('metadata.tsv', metadataTsv(chosenRuns(), state.attrs), 'text/tab-separated-values'));
  $('btn-start-over').addEventListener('click', () => { try { localStorage.removeItem(STORE); } catch { /* none */ } location.reload(); });
  if (isTauri()) {
    $('desktop-download').hidden = false;
    $('btn-pick-dir').addEventListener('click', async () => {
      const dir = await pickDirectory('Folder for the reads');
      if (!dir) return;
      downloadDir = dir;
      $('dl-dir').textContent = dir;
      if (!state.readsDir) { state.readsDir = dir; $('reads-dir').value = dir; renderOut(); save(); }
      $('btn-download-now').disabled = false;
    });
    $('btn-download-now').addEventListener('click', async () => {
      const files = chosenRuns().flatMap((r) => [mates(r).fastq1, mates(r).fastq2].filter(Boolean)).map(({ url, name, md5, bytes }) => ({ url, name, md5, bytes }));
      try {
        await startDownload(downloadDir, files);
        pollDownload();
      } catch (e) { $('dl-status').textContent = `The download did not start: ${e?.message || e}`; }
      const fasterq = chosenRuns().filter((r) => !r.inEna);
      if (fasterq.length) $('dl-status').textContent += ` ${fasterq.length} run(s) are not in ENA yet: get them with download.sh (SRA tools).`;
    });
    $('btn-cancel-download').addEventListener('click', () => cancelDownload());
  }
}

await init({ module_or_path: new URL('../pkg-web/qrnamap_wasm_bg.wasm?v=__BUILD__', import.meta.url) });
wire();
try {
  const saved = JSON.parse(localStorage.getItem(STORE) || 'null');
  if (saved && Array.isArray(saved.runs) && saved.runs.length) {
    state = { ...state, ...saved };
    selected = new Set(saved.selected || []);
    $('reads-dir').value = state.readsDir || '';
    $('name-from').value = state.nameFrom || 'run';
    $('sra-runs').hidden = false;
    renderRuns();
    status(`${fmt(state.runs.length)} runs from the last search${state.query ? ` (${state.query})` : ''}.`);
    if (state.chosen.length) { $('sra-samples').hidden = false; $('sra-out').hidden = false; renderSamples(); }
  }
} catch { /* a damaged draft is ignored */ }
document.body.dataset.ready = '1'; // the tests wait for this
