// Quantification of the samples in the page worker, up to "Samples at a time" of them at once (PROTOCOL.md, messages `quant` and `quant-cancel`).
// For each sample: the worker reads the preview reads, runs kallisto quant and checks its output; the page then sums the
// transcript counts per gene with `gene_counts` of qrnamap-wasm (the same code as the command-line tool) and the tx2gene
// table of the genome step. The page keeps only the gene counts and the mapping numbers of each sample.
// Cancel stops the sample in the worker (the reading stops and ToolRunner terminates the kallisto worker). The page worker
// and its index stay, so a new run needs no new index.
import { gene_counts } from '../pkg-web/qrnamap_wasm.js?v=__BUILD__';
import { HARD_LIMIT } from './preview-limit.js?v=__BUILD__';
import { isTauri, runNativeQuant, cancelNativeQuant } from './tauri-bridge.js?v=__BUILD__';

/** The largest value of the page field "Read pairs per sample". The N of each sample also depends on its read length (preview-limit.js). */
export const MAX_PAIRS = HARD_LIMIT;

const fmt = (n) => Number(n).toLocaleString('en-US');

/** The label of every result made from a preview of `n` pairs. */
export const previewLabel = (n) => `preview of the first ${fmt(n)} pairs`;

/**
 * The preview of the counted samples: `{ n, label, full? }`; `full` is true when every sample counted all its reads. `n` is the N that every counted sample used, or null when the samples used
 * different N (then the label gives the range, and each sample has its own `previewN`). Empty label when no sample is counted.
 */
export function previewOf(samples) {
  const done = samples.filter((s) => s.status === 'done');
  if (!done.length) return { n: null, label: '' };
  // Every read counted: streamed in the page (allReads) or by native kallisto from disk (desktop app).
  if (done.every((s) => s.allReads || s.native)) {
    return { n: null, full: true, label: done.every((s) => s.native) ? 'all reads (native kallisto, from disk)' : 'all reads' };
  }
  const used = [...new Set(done.filter((s) => !s.allReads && !s.native).map((s) => s.previewN))].sort((a, b) => a - b);
  if (!used.length) return { n: null, label: '' };
  if (used.length === 1) return { n: used[0], label: previewLabel(used[0]) };
  return { n: null, label: `preview of the first ${fmt(used[0])} to ${fmt(used[used.length - 1])} pairs (the N of each sample is in its row)` };
}

/**
 * How many samples the page counts at a time when the page does not say (the "Samples at a time" choice is "auto"). Each sample
 * runs in its own kallisto worker with its own copy of the index, so the cost is memory: a sample peaks at up to 1.5 GiB of the
 * whole browser (docs/browser/page-v1-measurements.md). 2 on a computer with 4 or more cores; 3 with 8 or more cores and a
 * reported 8 GB of memory (navigator.deviceMemory, Chromium only: it reports at most 8); else 1.
 */
export function autoParallel(cores = globalThis.navigator?.hardwareConcurrency || 1, memoryGB = globalThis.navigator?.deviceMemory || 0) {
  if (memoryGB && memoryGB < 4) return 1;
  if (cores >= 8 && memoryGB >= 8) return 3;
  return cores >= 4 ? 2 : 1;
}

/** The largest number of samples at a time the page accepts. */
export const MAX_PARALLEL = 4;

/**
 * `app`: { state, getWorker, nextId } (window.qrnamapApp). `onChange(sample)` is called when a sample changes.
 * `onProgress({ text, sample (index), name, parallel (true when several samples run at a time) })`.
 * Returns { run(jobs, pairs), cancel(), busy() }. A job: { name, covariates, mate1 (File), mate2 (File or null), fragment ([mean, sd] or null) }.
 *
 * In the page, up to `parallel` samples run at the same time, in the order of the table (each its own `quant` request; the page
 * worker runs each kallisto in its own worker). A sample that fails with a memory error while others ran beside it is run once
 * more, alone, after the others. The desktop app's native kallisto runs one sample at a time (it uses all cores itself).
 */
export function createQuant(app, { onChange = () => {}, onProgress = () => {} } = {}) {
  let current = null; // the running run: { cancelRequested, active: Map(id -> { worker, reject, listener }) }
  let runNumber = 0;

  const stopListening = (ctl, id) => {
    const r = ctl.active.get(id);
    if (r) r.worker.removeEventListener('message', r.listener);
    ctl.active.delete(id);
  };

  function request(ctl, message, report) {
    return new Promise((resolve, reject) => {
      const worker = app.getWorker();
      const id = app.nextId();
      const listener = ({ data }) => {
        if (data.id !== id) return;
        if (data.type === 'progress') report(data);
        else if (data.type === 'quant-done' && ctl.cancelRequested) {
          // The worker finished the sample before it read the cancel: the user asked to cancel, so the counts are not used.
          stopListening(ctl, id); reject(Object.assign(new Error('Cancelled.'), { kind: 'cancelled' }));
        } else if (data.type === 'quant-done') { stopListening(ctl, id); resolve(data); }
        else if (data.type === 'error') { stopListening(ctl, id); reject(Object.assign(new Error(data.message), { kind: data.kind })); }
      };
      worker.addEventListener('message', listener);
      ctl.active.set(id, { worker, reject, listener });
      worker.postMessage({ ...message, type: 'quant', id });
    });
  }

  /** The page worker was replaced (cancel or change of the genome, or a crash): its index is gone, and so is every open request. */
  window.addEventListener('qrnamap:worker-replaced', ({ detail }) => {
    if (!current) return;
    const ctl = current;
    for (const [id, { reject }] of [...ctl.active]) {
      stopListening(ctl, id);
      reject(Object.assign(new Error(`The page worker was replaced (${detail?.reason || 'unknown reason'}), so the kallisto index is gone. Build the genome index again (step 1), then count the reads again.`), { kind: 'lost' }));
    }
  });

  /**
   * `pairs`: the page field (an upper bound). `limitOverride`: the measurement option ?preview_pairs (replaces the read-length limit), or 0.
   * `allReads`: kallisto reads every read of the files, streamed from the File objects (worker.js quantAllReads); `pairs` is then unused.
   * `strandedness`: `unstranded`, `forward` or `reverse`, for every sample (the `--strandedness` of the command-line tool).
   * `parallel`: samples at a time in the page (1 to MAX_PARALLEL; default autoParallel()).
   */
  async function run(jobs, pairs, limitOverride = 0, { allReads = false, strandedness = 'unstranded', parallel = autoParallel() } = {}) {
    const mine = ++runNumber;
    const state = app.state;
    state.preview = { n: null, label: '' };
    state.samples = jobs.map((j) => ({
      name: j.name,
      covariates: { ...j.covariates },
      fastq1: j.mate1?.name || (j.paths1 ? j.paths1.map((p) => p.split(/[\\/]/).pop()).join(',') : '') || j.fastq1 || '',
      fastq2: j.mate2?.name || (j.paths2 ? j.paths2.map((p) => p.split(/[\\/]/).pop()).join(',') : '') || j.fastq2 || '',
      status: 'waiting', nPairs: 0, processed: 0, pseudoaligned: 0,
      fraction: 0, allPairs: false, previewN: 0, readLength: 0, geneCounts: null, error: '', warning: '', reruns: 0, strandedness,
    }));
    state.samplesPhase = 'running';
    state.samples.forEach(onChange);

    const isDesktopNative = isTauri() &&
      (document.getElementById('mode-native')?.checked ?? true) &&
      jobs.some((j) => j.paths1 && j.paths1.length > 0);

    if (isDesktopNative) {
      if (!state.nativeIndexPath) {
        onProgress({ text: 'Preparing native kallisto index on disk...' });
        const path = await app.prepareNativeIndex?.({ say: (text) => onProgress({ text }) });
        if (!path) {
          throw new Error(`The native kallisto has no index it can read${state.nativeIndexError ? ` (${state.nativeIndexError})` : ''}. Build the genome index in step 1 again, or choose "In the page".`);
        }
      }
    }

    const width = isDesktopNative ? 1 : Math.max(1, Math.min(MAX_PARALLEL, Math.floor(Number(parallel)) || 1, jobs.length));
    const ctl = { cancelRequested: false, active: new Map() };
    current = ctl;
    state.quantParallel = width;
    let stop = null; // 'cancelled', 'lost' or 'superseded': no new sample starts
    const retryAlone = []; // samples that ran out of memory beside others

    /** Count sample `i`. `alone`: no other sample runs beside it (then a memory error is final). */
    async function one(i, alone) {
      const job = jobs[i];
      const sample = state.samples[i];
      const report = (p) => onProgress({ ...p, sample: i, name: job.name, parallel: width > 1 });
      sample.status = 'running';
      onChange(sample);
      let keepFiles = false;
      try {
        if (isDesktopNative && job.paths1 && job.paths1.length > 0) {
          const started = Date.now();
          const tick = () => {
            const s = Math.round((Date.now() - started) / 1000);
            report({ text: `Running native kallisto on ${job.name}: all reads from disk (full depth), ${Math.floor(s / 60)}m ${String(s % 60).padStart(2, '0')}s` });
          };
          tick();
          const timer = setInterval(tick, 1000);
          const resp = await runNativeQuant({
            name: job.name,
            fastq1: job.paths1,
            fastq2: job.paths2 || [],
            index_path: state.nativeIndexPath,
            tx2gene: state.tx2gene,
            strandedness,
            fragment_mean: job.fragment ? job.fragment[0] : null,
            fragment_sd: job.fragment ? job.fragment[1] : null,
            threads: null,
            out_dir: null,
          }).catch((e) => {
            const msg = typeof e === 'string' ? e : e?.message || String(e);
            throw Object.assign(new Error(msg), { kind: /^Cancelled/.test(msg) ? 'cancelled' : 'kallisto' });
          }).finally(() => clearInterval(timer));
          Object.assign(sample, {
            status: 'done',
            nPairs: resp.n_processed,
            processed: resp.n_processed,
            pseudoaligned: resp.n_pseudoaligned,
            fraction: resp.p_pseudoaligned || (resp.n_processed ? resp.n_pseudoaligned / resp.n_processed : 0),
            allPairs: true,
            geneCounts: resp.gene_counts,
            reruns: 0,
            args: resp.args,
            warning: resp.warning || '',
            previewN: 0,
            readLength: 0,
            native: true,
          });
        } else {
          const done = await request(ctl, { name: job.name, mate1: job.mate1, mate2: job.mate2, pairs, limitOverride, allReads, fragment: job.fragment, strandedness, nTranscripts: state.nTranscripts, parallel: width }, report);
          const counts = JSON.parse(gene_counts(done.abundance, state.tx2gene));
          Object.assign(sample, {
            status: 'done', nPairs: done.nPairs, processed: done.runInfo.n_processed, pseudoaligned: done.runInfo.n_pseudoaligned,
            fraction: done.nPairs ? done.runInfo.n_pseudoaligned / done.nPairs : 0, allPairs: done.wholeFile, geneCounts: counts.counts,
            reruns: done.reruns, args: done.args, warning: done.warning || '', previewN: done.previewN, readLength: done.readLength,
            allReads: done.limitSource === 'all reads',
          });
        }
      } catch (error) {
        if (mine !== runNumber) { stop = 'superseded'; return; } // a newer run took over
        if (!alone && error.kind === 'memory' && !ctl.cancelRequested) {
          // Out of memory beside other samples: run it again alone, after the others.
          keepFiles = true;
          retryAlone.push(i);
          Object.assign(sample, { status: 'waiting', error: '' });
          onChange(sample);
          return;
        }
        const message = typeof error === 'string' ? `The gene counts could not be made: ${error}` : error.message; // gene_counts throws a string
        Object.assign(sample, { status: error.kind === 'cancelled' || ctl.cancelRequested ? 'cancelled' : 'error', error: message, kind: error.kind || 'internal' });
        if (error.kind === 'lost') stop = 'lost';
        else if (error.kind === 'cancelled' || ctl.cancelRequested) stop ??= 'cancelled';
      } finally {
        if (!keepFiles) {
          job.mate1 = null; // the page keeps no reference to the files of a finished sample
          job.mate2 = null;
        }
      }
      state.preview = previewOf(state.samples);
      onChange(sample);
      if (mine !== runNumber) stop = 'superseded';
    }

    let next = 0;
    const lane = async () => {
      while (!stop && !ctl.cancelRequested && next < jobs.length) await one(next++, width === 1);
    };
    await Promise.all(Array.from({ length: width }, lane));
    for (const i of retryAlone) {
      if (stop || ctl.cancelRequested) break;
      onProgress({ text: `Sample ${jobs[i].name} ran out of memory beside other samples; counting it again on its own.`, sample: i, name: jobs[i].name, parallel: false });
      state.samples[i].ranAlone = true;
      await one(i, true);
    }
    if (stop === 'superseded' || mine !== runNumber) return;
    if (current === ctl) current = null;
    if (stop || ctl.cancelRequested) {
      state.samples.filter((s) => s.status === 'waiting' || s.status === 'running').forEach((s) => { s.status = 'not run'; onChange(s); });
      state.samplesPhase = stop === 'lost' ? 'lost' : 'cancelled';
      return;
    }
    state.samplesPhase = 'done';
    document.dispatchEvent(new CustomEvent('qrnamap:samples-done', { detail: { samples: state.samples, preview: state.preview } }));
  }

  /** Stop the running samples. The worker stops reading or terminates their kallisto workers and answers `error` kind `cancelled`. */
  function cancel() {
    const ctl = current;
    if (!ctl) return;
    ctl.cancelRequested = true;
    if (isTauri()) cancelNativeQuant().catch(() => {}); // a no-op when no native run is going
    for (const [id, { worker }] of ctl.active) worker.postMessage({ type: 'quant-cancel', id });
  }

  return { run, cancel, busy: () => app.state.samplesPhase === 'running' };
}
