// Web Worker: runs the stepwright WebAssembly module off the main thread.
import init, { Model, version } from "./pkg/stepwright_wasm.js";

let ready = init();
let model = null;
let lastBytes = null;

self.onmessage = async (e) => {
  const msg = e.data;
  try {
    await ready;
    if (msg.type === "load" || msg.type === "retess") {
      if (msg.type === "load") lastBytes = new Uint8Array(msg.bytes);
      if (model) { model.free(); model = null; }
      const t0 = performance.now();
      model = new Model(lastBytes, msg.relative, msg.angle);
      const glb = model.export("glb");
      const info = JSON.parse(model.info());
      info.total_ms = performance.now() - t0;
      self.postMessage({ type: "loaded", glb, info, version: version() }, [glb.buffer]);
    } else if (msg.type === "export") {
      const bytes = model.export(msg.format);
      self.postMessage({ type: "exported", format: msg.format, bytes }, [bytes.buffer]);
    }
  } catch (err) {
    self.postMessage({ type: "error", message: String(err && err.message ? err.message : err) });
  }
};
