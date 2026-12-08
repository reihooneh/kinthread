// The 3D centrepiece: a crown of 22 chromosome pairs with Giemsa-like bands.
// Shared DNA lights up segment by segment when a new meiosis is simulated.
import * as THREE from '../vendor/three.module.min.js';

const SLICE_CM = 3;      // one instanced slice per 3 cM
const RADIUS = 6.2;
const HEIGHT_PER_CM = 6.0 / 290;

function css(name, fallback) {
  const v = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  return v || fallback;
}

// deterministic band pattern per chromosome
function bandShade(chrom, cm) {
  const x = Math.sin(chrom * 12.9898 + Math.floor(cm / 7) * 78.233) * 43758.5453;
  return x - Math.floor(x) > 0.55;
}

export function mountKaryotype(container, lengths, { interactive = true } = {}) {
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: false });
  renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  container.append(renderer.domElement);
  renderer.domElement.setAttribute('aria-hidden', 'true');

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(34, 1, 0.1, 100);
  scene.add(new THREE.HemisphereLight(0xffffff, 0x8890b0, 1.6));
  const key = new THREE.DirectionalLight(0xffffff, 1.8);
  key.position.set(6, 10, 8);
  scene.add(key);

  const light = new THREE.Color(css('--band-light', '#d9deea'));
  const dark = new THREE.Color(css('--band-dark', '#8a93b3'));
  const hot = new THREE.Color(css('--ibd', '#d23f7a'));
  const hot2 = new THREE.Color(css('--ibd2', '#f0a43a'));

  // count slices
  const slices = [];
  lengths.forEach((L, c) => {
    const n = Math.max(4, Math.round(L / SLICE_CM));
    for (const homolog of [0, 1]) for (let k = 0; k < n; k++) slices.push({ c, homolog, k, n, cm: (k + 0.5) * (L / n) });
  });
  const geo = new THREE.CylinderGeometry(0.21, 0.21, 1, 16, 1, true);
  const mat = new THREE.MeshStandardMaterial({ roughness: 0.55, metalness: 0.05 });
  const mesh = new THREE.InstancedMesh(geo, mat, slices.length);
  const capGeo = new THREE.SphereGeometry(0.21, 16, 10);
  const caps = new THREE.InstancedMesh(capGeo, new THREE.MeshStandardMaterial({ roughness: 0.55, color: dark }), lengths.length * 4);
  const group = new THREE.Group();
  group.add(mesh, caps);
  scene.add(group);
  // a faint plinth ring under the crown
  const ringGeo = new THREE.TorusGeometry(RADIUS, 0.05, 8, 96);
  const ring = new THREE.Mesh(ringGeo, new THREE.MeshBasicMaterial({ color: hot, transparent: true, opacity: 0.35 }));
  ring.rotation.x = Math.PI / 2;
  ring.position.y = -3.4;
  scene.add(ring);

  const m = new THREE.Matrix4(), q = new THREE.Quaternion(), sc = new THREE.Vector3(), p = new THREE.Vector3();
  const base = [];
  const placeOf = (c, homolog) => {
    const ang = (c / lengths.length) * Math.PI * 2;
    const off = homolog ? 0.25 : -0.25;
    const tx = -Math.sin(ang), tz = Math.cos(ang);
    return { x: Math.cos(ang) * RADIUS + tx * off, z: Math.sin(ang) * RADIUS + tz * off };
  };
  slices.forEach((s, i) => {
    const L = lengths[s.c], h = L * HEIGHT_PER_CM, sliceH = h / s.n;
    const { x, z } = placeOf(s.c, s.homolog);
    p.set(x, -3.2 + (s.k + 0.5) * sliceH + 0.3, z);
    sc.set(1, sliceH * 1.02, 1);
    m.compose(p, q, sc);
    mesh.setMatrixAt(i, m);
    const col = bandShade(s.c, s.cm) ? dark : light;
    base.push(col.clone());
    mesh.setColorAt(i, col);
  });
  let ci = 0;
  lengths.forEach((L, c) => {
    const h = L * HEIGHT_PER_CM;
    for (const homolog of [0, 1]) {
      const { x, z } = placeOf(c, homolog);
      for (const end of [-1, 1]) {
        p.set(x, -3.2 + 0.3 + (end > 0 ? h : 0), z); sc.set(1, 1, 1);
        m.compose(p, q, sc); caps.setMatrixAt(ci++, m);
      }
    }
  });
  mesh.instanceMatrix.needsUpdate = true;
  mesh.instanceColor.needsUpdate = true;

  // target colours, animated towards
  const target = base.map((c) => c.clone());
  const current = base.map((c) => c.clone());

  function setSegments(segments) {
    slices.forEach((s, i) => {
      const hit = segments.find((g) => g.chrom === s.c + 1 && s.cm >= g.start && s.cm <= g.end);
      let col = base[i];
      if (hit && (s.homolog === 0 || hit.full)) col = hit.full && s.homolog === 1 ? hot2 : hot;
      target[i].copy(col);
    });
    t0 = performance.now();
  }

  let angle = 0.6, tilt = 0.32, dragging = false, lastX = 0, lastY = 0, raf = 0, t0 = 0;
  const onDown = (e) => { dragging = true; lastX = e.clientX; lastY = e.clientY; renderer.domElement.setPointerCapture?.(e.pointerId); };
  const onMove = (e) => {
    if (!dragging) return;
    angle += (e.clientX - lastX) * 0.008;
    tilt = Math.max(-0.1, Math.min(0.9, tilt + (e.clientY - lastY) * 0.004));
    lastX = e.clientX; lastY = e.clientY;
  };
  const onUp = () => { dragging = false; };
  if (interactive) {
    renderer.domElement.style.touchAction = 'pan-y';
    renderer.domElement.addEventListener('pointerdown', onDown);
    renderer.domElement.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
  }

  function resize() {
    const w = Math.max(1, container.clientWidth), h = Math.max(1, container.clientHeight);
    renderer.setSize(w, h, false);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
  }
  const ro = new ResizeObserver(resize);
  ro.observe(container);
  resize();

  function frame(now) {
    raf = requestAnimationFrame(frame);
    if (!dragging && !reduce) angle += 0.0022;
    const dist = 21;
    camera.position.set(Math.cos(angle) * dist * Math.cos(tilt), 1 + Math.sin(tilt) * dist, Math.sin(angle) * dist * Math.cos(tilt));
    camera.lookAt(0, -1.0, 0);
    // colour sweep: slices update from the bottom of each chromosome upwards
    const k = reduce ? 1 : Math.min(1, (now - t0) / 900);
    let changed = false;
    slices.forEach((s, i) => {
      const gate = (s.k / s.n) <= k ? 0.25 : 0;
      if (gate && !current[i].equals(target[i])) {
        current[i].lerp(target[i], k >= 1 ? 1 : gate);
        mesh.setColorAt(i, current[i]);
        changed = true;
      }
    });
    if (changed) mesh.instanceColor.needsUpdate = true;
    renderer.render(scene, camera);
  }
  raf = requestAnimationFrame(frame);

  function dispose() {
    cancelAnimationFrame(raf);
    ro.disconnect();
    window.removeEventListener('pointerup', onUp);
    geo.dispose(); capGeo.dispose(); ringGeo.dispose(); ring.material.dispose(); mat.dispose(); caps.material.dispose();
    renderer.dispose();
    renderer.domElement.remove();
  }
  return { setSegments, dispose };
}
