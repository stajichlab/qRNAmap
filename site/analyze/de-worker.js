// The DESeq2 worker (a module worker): runs the Rust port of DESeq2 (qrnamap-core, compiled to WebAssembly) off the
// page's main thread, so the page stays responsive during the fit. One request at a time.
//   in:  {id, counts_tsv, samples_tsv, design, contrast}   (contrast: "factor,level,reference")
//   out: {id, result, ms}   result: the JSON object of qrnamap-wasm `deseq` ({ok, rows, diagnostics, notes} or
//        {ok: false, kind, error}); ms: the time of the fit in this worker.
import init, { deseq } from '../pkg-web/qrnamap_wasm.js?v=__BUILD__';

const ready = init({ module_or_path: new URL('../pkg-web/qrnamap_wasm_bg.wasm?v=__BUILD__', import.meta.url) });

self.onmessage = async (event) => {
  const { id, ...request } = event.data;
  try {
    await ready;
    const t0 = performance.now();
    const result = JSON.parse(deseq(JSON.stringify(request)));
    self.postMessage({ id, result, ms: performance.now() - t0 });
  } catch (error) {
    // A trap in the WebAssembly (for example out of memory) ends up here, not in the JSON.
    self.postMessage({ id, result: { ok: false, kind: 'crash', error: error?.message || String(error) }, ms: 0 });
  }
};
