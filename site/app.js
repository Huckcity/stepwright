import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";

const SAMPLES = [
  ["bracket_02.step", "Bracket"],
  ["assembly_01.step", "Assembly (14 parts)"],
  ["sweep_helix_03.step", "Helical sweep"],
  ["loft_06.step", "Spline loft"],
  ["revolve_spline_02.step", "Revolved spline"],
  ["fillet_box_05.step", "Filleted block"],
];
const TOLS = [0.004, 0.002, 0.001, 0.0005, 0.00025];

const $ = (id) => document.getElementById(id);
const worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
let fileName = "model";
let haveModel = false;

// ---------------------------------------------------------------- three.js scene
const view = $("viewport");
const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
view.appendChild(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(35, 1, 0.001, 1000);
camera.position.set(0.3, 0.25, 0.3);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
scene.add(new THREE.HemisphereLight(0xf7f3ea, 0x8a93a6, 1.6));
const key = new THREE.DirectionalLight(0xffffff, 2.2);
key.position.set(2, 3, 2);
scene.add(key);
const rim = new THREE.DirectionalLight(0xffe2d6, 0.9);
rim.position.set(-2, 1, -3);
scene.add(rim);
const grid = new THREE.GridHelper(1, 20, 0x8a96b0, 0xc9ccd4);
grid.material.transparent = true;
grid.material.opacity = 0.55;
scene.add(grid);
let current = null;
let wire = false;

function resize() {
  const r = view.getBoundingClientRect();
  renderer.setSize(r.width, r.height, false);
  camera.aspect = r.width / Math.max(r.height, 1);
  camera.updateProjectionMatrix();
}
new ResizeObserver(resize).observe(view);
resize();
renderer.setAnimationLoop(() => {
  controls.update();
  renderer.render(scene, camera);
});

function fit(iso = false) {
  if (!current) return;
  const box = new THREE.Box3().setFromObject(current);
  const size = box.getSize(new THREE.Vector3());
  const center = box.getCenter(new THREE.Vector3());
  const r = Math.max(size.length() / 2, 1e-6);
  const dist = r / Math.sin((camera.fov * Math.PI) / 360) * 1.1;
  const dir = iso ? new THREE.Vector3(1, 0.8, 1).normalize() : camera.position.clone().sub(controls.target).normalize();
  camera.near = dist / 1000;
  camera.far = dist * 100;
  camera.position.copy(center).addScaledVector(dir, dist);
  controls.target.copy(center);
  camera.updateProjectionMatrix();
  grid.scale.setScalar(r * 4);
  grid.position.set(center.x, box.min.y - r * 0.02, center.z);
}

function show(glb) {
  const loader = new GLTFLoader();
  loader.parse(glb.buffer, "", (gltf) => {
    if (current) {
      scene.remove(current);
      current.traverse((o) => { if (o.geometry) o.geometry.dispose(); });
    }
    current = gltf.scene;
    current.traverse((o) => {
      if (o.isMesh) {
        o.material.side = THREE.DoubleSide;
        o.material.wireframe = wire;
        o.material.flatShading = false;
      }
    });
    scene.add(current);
    fit(true);
  }, (err) => setStatus("Could not display mesh: " + err, true));
}

// ---------------------------------------------------------------- UI
function setStatus(t, err = false) {
  $("status").textContent = t;
  $("status").classList.toggle("error", err);
}
function busy(on, text) {
  $("busy").hidden = !on;
  if (text) $("busytext").textContent = text;
}
const fmt = (x, d = 1) => x.toLocaleString(undefined, { maximumFractionDigits: d });
function fmtVol(mm3) {
  if (mm3 >= 1e9) return fmt(mm3 / 1e9, 3) + " m³";
  if (mm3 >= 1e3) return fmt(mm3 / 1e3, 2) + " cm³";
  return fmt(mm3, 2) + " mm³";
}
function fmtArea(mm2) {
  if (mm2 >= 1e6) return fmt(mm2 / 1e6, 3) + " m²";
  if (mm2 >= 100) return fmt(mm2 / 100, 2) + " cm²";
  return fmt(mm2, 2) + " mm²";
}

function updateTolLabels() {
  $("tolout").textContent = (TOLS[+$("tol").value] * 100).toFixed(3).replace(/0+$/, "") + "% of size";
  $("angout").textContent = $("ang").value + "°";
}
updateTolLabels();

function load(bytes, name) {
  fileName = name.replace(/\.[^.]+$/, "");
  busy(true, "Reading " + name + "…");
  setStatus("Processing " + name + "…");
  worker.postMessage({ type: "load", bytes, relative: TOLS[+$("tol").value], angle: +$("ang").value }, [bytes]);
}
function retess() {
  if (!haveModel) return;
  busy(true, "Re-tessellating…");
  worker.postMessage({ type: "retess", relative: TOLS[+$("tol").value], angle: +$("ang").value });
}

worker.onmessage = (e) => {
  const m = e.data;
  if (m.type === "loaded") {
    busy(false);
    haveModel = true;
    $("ver").textContent = "v" + m.version;
    document.querySelectorAll(".exports button").forEach((b) => (b.disabled = false));
    const i = m.info;
    $("m-source").textContent = (i.source || "").trim() || (i.schema.startsWith("IGES") ? "IGES" : "STEP");
    $("m-faces").textContent = fmt(i.faces, 0) + (i.failed_faces ? ` (${i.failed_faces} failed)` : "");
    $("m-solids").textContent = `${i.solids} solid${i.solids === 1 ? "" : "s"} · ${i.instances} inst.`;
    $("m-water").innerHTML = i.solids === 0 ? "—" : i.open_solids === 0 ? '<span class="badge ok">ALL CLOSED</span>' : `<span class="badge bad">${i.open_solids} OPEN</span>`;
    $("m-tris").textContent = fmt(i.triangles, 0);
    $("m-vol").textContent = i.solids ? fmtVol(i.volume_mm3) : "—";
    $("m-area").textContent = fmtArea(i.area_mm2);
    $("m-read").textContent = fmt(i.read_ms, 1) + " ms";
    $("m-tess").textContent = fmt(i.tess_ms, 1) + " ms";
    const parts = $("parts");
    parts.innerHTML = "";
    const shown = i.parts.slice(0, 200);
    for (const p of shown) {
      const li = document.createElement("li");
      const name = p.name || p.body || "body";
      li.innerHTML = `<span class="pn" title="${name}">${p.solid ? (p.watertight ? "■" : "□") : "◇"} ${name}</span><span class="pv">${p.solid ? fmtVol(p.volume) : fmt(p.triangles, 0) + " tri"}</span>`;
      parts.appendChild(li);
    }
    if (!shown.length) parts.innerHTML = '<li class="empty">No bodies</li>';
    show(m.glb);
    setTimeout(() => {
      if (current) {
        const s = new THREE.Box3().setFromObject(current).getSize(new THREE.Vector3()).multiplyScalar(1000);
        $("m-size").textContent = `${fmt(s.x, 1)} × ${fmt(s.z, 1)} × ${fmt(s.y, 1)} mm`;
      }
    }, 0);
    setStatus(`${fileName}: ${fmt(i.triangles, 0)} triangles in ${fmt(i.read_ms + i.tess_ms, 0)} ms`);
  } else if (m.type === "exported") {
    const blob = new Blob([m.bytes], { type: "application/octet-stream" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `${fileName}.${m.format}`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 5000);
    busy(false);
  } else if (m.type === "error") {
    busy(false);
    setStatus("Error: " + m.message, true);
  }
};

// file input & drag-drop
$("file").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  if (f) load(await f.arrayBuffer(), f.name);
});
const drop = $("drop");
["dragenter", "dragover"].forEach((t) => document.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("over"); }));
["dragleave", "drop"].forEach((t) => document.addEventListener(t, (e) => { e.preventDefault(); if (t === "dragleave" && e.relatedTarget) return; drop.classList.remove("over"); }));
document.addEventListener("drop", async (e) => {
  const f = e.dataTransfer.files[0];
  if (f) load(await f.arrayBuffer(), f.name);
});

// samples
for (const [file, label] of SAMPLES) {
  const b = document.createElement("button");
  b.textContent = label;
  b.addEventListener("click", async () => {
    busy(true, "Fetching sample…");
    const r = await fetch("samples/" + file);
    load(await r.arrayBuffer(), file);
  });
  $("samples").appendChild(b);
}

$("tol").addEventListener("input", updateTolLabels);
$("ang").addEventListener("input", updateTolLabels);
$("tol").addEventListener("change", retess);
$("ang").addEventListener("change", retess);
document.querySelectorAll(".exports button").forEach((b) =>
  b.addEventListener("click", () => {
    busy(true, "Writing " + b.dataset.fmt.toUpperCase() + "…");
    worker.postMessage({ type: "export", format: b.dataset.fmt });
  })
);
$("fit").addEventListener("click", () => fit(false));
$("iso").addEventListener("click", () => fit(true));
$("edges").addEventListener("click", () => {
  wire = !wire;
  if (current) current.traverse((o) => { if (o.isMesh) o.material.wireframe = wire; });
});

// deep link: ?sample=name
const q = new URLSearchParams(location.search).get("sample");
if (q) {
  const s = SAMPLES.find(([f]) => f.startsWith(q));
  if (s) fetch("samples/" + s[0]).then((r) => r.arrayBuffer()).then((b) => load(b, s[0]));
}
