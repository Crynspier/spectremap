const SPECIES_NAMES = [
  "Gamma (Mystic)",
  "Delta",
  "Theta",
  "Lambda",
  "Xi",
  "Pi",
  "Sigma",
  "Phi",
  "Psi",
];

const VS_SRC = `#version 300 es
precision highp float;
const vec2 POS[3] = vec2[3](vec2(-1.0, -1.0), vec2(3.0, -1.0), vec2(-1.0, 3.0));
out vec2 v_uv;
void main() {
    gl_Position = vec4(POS[gl_VertexID], 0.0, 1.0);
    v_uv = POS[gl_VertexID] * 0.5 + 0.5;
}`;

const FS_BODY = `
const vec3 SPECIES_PAL[9] = vec3[9](
    vec3(0.76, 0.25, 0.22),
    vec3(0.18, 0.43, 0.72),
    vec3(0.20, 0.56, 0.44),
    vec3(0.80, 0.56, 0.18),
    vec3(0.46, 0.34, 0.68),
    vec3(0.74, 0.35, 0.52),
    vec3(0.19, 0.56, 0.62),
    vec3(0.44, 0.62, 0.24),
    vec3(0.80, 0.42, 0.22)
);

vec3 hsv2rgb(vec3 c) {
    vec3 p = abs(fract(c.xxx + vec3(1.0, 2.0 / 3.0, 1.0 / 3.0)) * 6.0 - 3.0);
    return c.z * mix(vec3(1.0), clamp(p - 1.0, 0.0, 1.0), c.y);
}

uint hash2u(ivec2 p) {
    uint h = uint(p.x) * 374761393u + uint(p.y) * 668265263u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return h ^ (h >> 16u);
}

vec3 sampleWang(vec2 wp) {
    vec2 g = wp * 0.38;
    ivec2 cell = ivec2(floor(g));
    vec2 f = fract(g);
    uint h = hash2u(cell);
    int r = int(h & 3u);
    vec2 uv = f;
    if (r == 1) uv = vec2(1.0 - f.y, f.x);
    else if (r == 2) uv = vec2(1.0 - f.x, 1.0 - f.y);
    else if (r == 3) uv = vec2(f.y, 1.0 - f.x);
    vec3 col = texture(u_tex, uv).rgb;
    float edge = min(min(f.x, 1.0 - f.x), min(f.y, 1.0 - f.y));
    float line = smoothstep(0.0, 0.03, edge);
    return mix(col * 0.45, col, mix(1.0, line, u_edge_alpha));
}

void main() {
    float aspect = u_res.x / max(1.0, u_res.y);
    vec2 ndc = v_uv * 2.0 - 1.0;
    vec2 wp = u_cam + vec2(ndc.x * aspect, ndc.y) * u_scale;

    if (v_uv.x < u_split) {
        if (u_left_mode == 0) {
            vec2 uv = wp * 0.38;
            vec3 col = texture(u_tex, uv).rgb;
            vec2 f = fract(uv);
            float edge = min(min(f.x, 1.0 - f.x), min(f.y, 1.0 - f.y));
            float line = smoothstep(0.0, 0.025, edge);
            col = mix(col * 0.45, col, mix(1.0, line, u_edge_alpha));
            fragColor = vec4(col, 1.0);
        } else {
            fragColor = vec4(sampleWang(wp), 1.0);
        }
        return;
    }

    SpectreTile t = spectre_query(wp);
    if (!t.found) {
        fragColor = vec4(0.92, 0.90, 0.85, 1.0);
        return;
    }

    float pxSize = (2.0 * u_scale) / max(1.0, u_res.y);
    float edgeLine = smoothstep(pxSize * 0.8, pxSize * 2.2, t.edge_dist);
    vec3 col;

    if (u_right_mode == 0) {
        vec2 offset = vec2(float(t.hash & 255u), float((t.hash >> 8u) & 255u)) / 255.0;
        vec3 base = texture(u_tex, t.local_xy * 0.38 + offset).rgb;
        float tint = 0.90 + 0.20 * float((t.hash >> 16u) & 255u) / 255.0;
        col = base * tint;
    } else if (u_right_mode == 1) {
        float shade = 0.84 + 0.24 * float(t.hash & 255u) / 255.0;
        col = SPECIES_PAL[t.species] * shade;
    } else if (u_right_mode == 2) {
        float contour = 0.5 + 0.5 * sin(t.edge_dist * 18.0);
        col = vec3(t.uv.x, t.uv.y, 0.35 + 0.45 * contour);
    } else {
        col = hsv2rgb(vec3(float(t.rot_step) / 12.0, 0.62, 0.84));
    }

    col = mix(col * 0.22, col, mix(1.0, edgeLine, u_edge_alpha));
    fragColor = vec4(col, 1.0);
}`;

const glCanvas = document.getElementById("glcanvas");
const ovCanvas = document.getElementById("overlay");
const ovCtx = ovCanvas.getContext("2d");
const viewport = document.getElementById("viewport");
const fallbackBanner = document.getElementById("fallback-banner");
const fallbackMsg = document.getElementById("fallback-msg");
const splitBar = document.getElementById("split-bar");
const splitHandle = document.getElementById("split-handle");

const gl = glCanvas.getContext("webgl2", {
  antialias: false,
  powerPreference: "high-performance",
});

function showFallback(message) {
  fallbackMsg.textContent = message;
  fallbackBanner.hidden = false;
}

if (!gl) {
  showFallback("WebGL2 is unavailable in this browser. Enable hardware acceleration or try a modern desktop/mobile browser.");
  throw new Error("WebGL2 unavailable");
}

let camX = 0.0;
let camY = 0.0;
let camScale = 14.0;
let splitX = 0.45;
let leftMode = 0;
let rightMode = 0;
let edgeAlpha = 0.35;
let wasmApi = null;
let hoverPoly = null;
let hoverNeighbors = [];
let glReady = false;
let prog = null;
let mainTex = null;
let uniforms = {};
let glslLibText = "";

function makeProceduralTexture() {
  const N = 256;
  const data = new Uint8Array(N * N * 4);
  const hash2 = (x, y) => {
    let n = Math.imul(x, 374761393) + Math.imul(y, 668265263);
    n = (n ^ (n >>> 13)) >>> 0;
    n = Math.imul(n, 1274126177) >>> 0;
    return ((n ^ (n >>> 16)) >>> 0) / 4294967295;
  };
  const smoothNoise = (u, v, freq) => {
    const x = u * freq;
    const y = v * freq;
    const ix = Math.floor(x);
    const iy = Math.floor(y);
    const fx = x - ix;
    const fy = y - iy;
    const sx = fx * fx * (3 - 2 * fx);
    const sy = fy * fy * (3 - 2 * fy);
    const x0 = ((ix % freq) + freq) % freq;
    const x1 = (x0 + 1) % freq;
    const y0 = ((iy % freq) + freq) % freq;
    const y1 = (y0 + 1) % freq;
    const a = hash2(x0, y0);
    const b = hash2(x1, y0);
    const c = hash2(x0, y1);
    const d = hash2(x1, y1);
    return (a * (1 - sx) + b * sx) * (1 - sy) + (c * (1 - sx) + d * sx) * sy;
  };

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const u = x / N;
      const v = y / N;
      const n1 = smoothNoise(u, v, 4);
      const n2 = smoothNoise(u + 0.13 * n1, v - 0.11 * n1, 8);
      const n3 = smoothNoise(u, v, 16);
      const n4 = smoothNoise(u, v, 32);
      const fbm = 0.45 * n1 + 0.3 * n2 + 0.17 * n3 + 0.08 * n4;
      const vein = Math.abs(Math.sin((u * 2.0 + v + 0.45 * fbm) * Math.PI)) ** 6.0;
      const spot = Math.exp(-((u - 0.32) ** 2 + (v - 0.65) ** 2) * 55.0);
      const idx = (y * N + x) * 4;
      data[idx] = Math.min(255, Math.max(0, Math.round((0.34 + 0.46 * fbm + 0.24 * vein + 0.2 * spot) * 255)));
      data[idx + 1] = Math.min(255, Math.max(0, Math.round((0.32 + 0.42 * fbm + 0.16 * vein + 0.1 * spot) * 255)));
      data[idx + 2] = Math.min(255, Math.max(0, Math.round((0.29 + 0.36 * fbm + 0.08 * vein - 0.04 * spot) * 255)));
      data[idx + 3] = 255;
    }
  }
  const tex = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, tex);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, N, N, 0, gl.RGBA, gl.UNSIGNED_BYTE, data);
  gl.generateMipmap(gl.TEXTURE_2D);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.REPEAT);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
  return tex;
}

function compileShader(type, src) {
  const sh = gl.createShader(type);
  gl.shaderSource(sh, src);
  gl.compileShader(sh);
  if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
    throw new Error(gl.getShaderInfoLog(sh) || "Shader compile error");
  }
  return sh;
}

function initGLResources() {
  const fsHeader = `#version 300 es
precision highp float;
precision highp int;
in vec2 v_uv;
out vec4 fragColor;
uniform vec2 u_res;
uniform vec2 u_cam;
uniform float u_scale;
uniform float u_split;
uniform int u_left_mode;
uniform int u_right_mode;
uniform float u_edge_alpha;
uniform sampler2D u_tex;
`;
  prog = gl.createProgram();
  gl.attachShader(prog, compileShader(gl.VERTEX_SHADER, VS_SRC));
  gl.attachShader(prog, compileShader(gl.FRAGMENT_SHADER, `${fsHeader}\n${glslLibText}\n${FS_BODY}`));
  gl.linkProgram(prog);
  if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
    throw new Error(gl.getProgramInfoLog(prog) || "Program link error");
  }
  gl.useProgram(prog);
  mainTex = makeProceduralTexture();
  uniforms = {
    res: gl.getUniformLocation(prog, "u_res"),
    cam: gl.getUniformLocation(prog, "u_cam"),
    scale: gl.getUniformLocation(prog, "u_scale"),
    split: gl.getUniformLocation(prog, "u_split"),
    left: gl.getUniformLocation(prog, "u_left_mode"),
    right: gl.getUniformLocation(prog, "u_right_mode"),
    edge: gl.getUniformLocation(prog, "u_edge_alpha"),
  };
  glReady = true;
}

glCanvas.addEventListener("webglcontextlost", (e) => {
  e.preventDefault();
  glReady = false;
  showFallback("WebGL2 context lost. Waiting for GPU recovery...");
});
glCanvas.addEventListener("webglcontextrestored", () => {
  fallbackBanner.hidden = true;
  initGLResources();
  resize();
});

function updateSplitUI() {
  const pct = Math.round(splitX * 100);
  splitBar.style.left = `${(splitX * 100).toFixed(2)}%`;
  splitHandle.setAttribute("aria-valuenow", String(pct));
  document.getElementById("label-left").textContent =
    leftMode === 0 ? "Square Grid Tiling" : "Wang Tiling (Periodic Grid)";
}

function resize() {
  const rect = viewport.getBoundingClientRect();
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  glCanvas.width = Math.max(1, Math.floor(rect.width * dpr));
  glCanvas.height = Math.max(1, Math.floor(rect.height * dpr));
  ovCanvas.width = glCanvas.width;
  ovCanvas.height = glCanvas.height;
  gl.viewport(0, 0, glCanvas.width, glCanvas.height);
  updateSplitUI();
}
window.addEventListener("resize", resize);

function screenToWorld(clientX, clientY) {
  const rect = viewport.getBoundingClientRect();
  const nx = ((clientX - rect.left) / rect.width) * 2 - 1;
  const ny = 1 - ((clientY - rect.top) / rect.height) * 2;
  const aspect = rect.width / Math.max(1, rect.height);
  return [camX + nx * aspect * camScale, camY + ny * camScale];
}

function worldToCanvas(wx, wy) {
  const aspect = ovCanvas.width / Math.max(1, ovCanvas.height);
  const nx = (wx - camX) / (aspect * camScale);
  const ny = (wy - camY) / camScale;
  return [(nx * 0.5 + 0.5) * ovCanvas.width, (0.5 - ny * 0.5) * ovCanvas.height];
}

function drawOverlay() {
  ovCtx.clearRect(0, 0, ovCanvas.width, ovCanvas.height);
  if (!hoverPoly) return;
  const drawPoly = (pts, stroke, fill, lw) => {
    ovCtx.beginPath();
    for (let i = 0; i < 14; i++) {
      const [cx, cy] = worldToCanvas(pts[i * 2], pts[i * 2 + 1]);
      if (i === 0) ovCtx.moveTo(cx, cy);
      else ovCtx.lineTo(cx, cy);
    }
    ovCtx.closePath();
    if (fill) {
      ovCtx.fillStyle = fill;
      ovCtx.fill();
    }
    ovCtx.strokeStyle = stroke;
    ovCtx.lineWidth = lw;
    ovCtx.stroke();
  };
  for (const nb of hoverNeighbors) {
    drawPoly(nb, "rgba(21, 128, 61, 0.9)", "rgba(21, 128, 61, 0.15)", 2);
  }
  drawPoly(hoverPoly, "#1d4ed8", "rgba(29, 78, 216, 0.22)", 3);
}

function formatPath(tid, depth) {
  const path = tid >> 1n;
  const sub = Number(tid & 1n);
  const slots = [];
  for (let l = Math.max(1, depth) - 1; l >= 0; l--) {
    slots.push(Number(((path >> BigInt(3 * l)) & 7n) ^ 1n));
  }
  return `D:${slots.join(".")}[${sub}]`;
}

function inspectAt(wx, wy) {
  if (!wasmApi) return;
  const t0 = performance.now();
  const nbCount = wasmApi.sm_query_with_neighbors(wx, wy);
  const us = (performance.now() - t0) * 1000;
  const out = new Float64Array(wasmApi.memory.buffer, wasmApi.sm_query_out_ptr(), 16);
  if (out[15] < 0.5) {
    hoverPoly = null;
    hoverNeighbors = [];
    return;
  }
  const tid = (BigInt(out[1]) << 32n) | BigInt(out[0]);
  const rot = Math.round(out[4]);
  const sp = Math.round(out[5]);
  const depth = Math.round(out[6]);

  document.getElementById("ins-xy").textContent = `${wx.toFixed(2)}, ${wy.toFixed(2)}`;
  document.getElementById("ins-id").textContent = `0x${tid.toString(16)}`;
  document.getElementById("ins-path").textContent = formatPath(tid, depth);
  document.getElementById("ins-sp").textContent = SPECIES_NAMES[sp] || "Unknown";
  document.getElementById("ins-depth").textContent = String(depth);
  document.getElementById("ins-rot").textContent = `${rot * 30}° (step ${rot})`;
  document.getElementById("ins-uv").textContent = `${out[10].toFixed(3)}, ${out[11].toFixed(3)}`;
  document.getElementById("ins-ed").textContent = out[12].toFixed(3);
  document.getElementById("ins-nb").textContent = String(nbCount);
  document.getElementById("ins-us").textContent = `${us.toFixed(1)} µs`;

  hoverPoly = Array.from(new Float64Array(wasmApi.memory.buffer, wasmApi.sm_poly_out_ptr(), 28));
  hoverNeighbors = [];
  const nbAll = new Float64Array(
    wasmApi.memory.buffer,
    wasmApi.sm_neighbor_polys_ptr(),
    nbCount * 28,
  );
  for (let i = 0; i < nbCount; i++) {
    hoverNeighbors.push(Array.from(nbAll.subarray(i * 28, (i + 1) * 28)));
  }
}

function updateZoomLabel() {
  document.getElementById("zoom-readout").textContent = `${(14.0 / camScale).toFixed(2)}×`;
}

// Unified Pointer Events (mouse + touch + stylus)
let activePointerId = null;
let draggingSplit = false;
let lastX = 0;
let lastY = 0;

splitHandle.addEventListener("pointerdown", (e) => {
  e.stopPropagation();
  draggingSplit = true;
  splitHandle.setPointerCapture(e.pointerId);
});
splitHandle.addEventListener("pointermove", (e) => {
  if (!draggingSplit) return;
  const rect = viewport.getBoundingClientRect();
  splitX = Math.min(0.95, Math.max(0.05, (e.clientX - rect.left) / rect.width));
  updateSplitUI();
});
splitHandle.addEventListener("pointerup", () => {
  draggingSplit = false;
});
splitHandle.addEventListener("pointercancel", () => {
  draggingSplit = false;
});
splitHandle.addEventListener("keydown", (e) => {
  if (e.key === "ArrowLeft") {
    splitX = Math.max(0.05, splitX - 0.03);
    updateSplitUI();
  } else if (e.key === "ArrowRight") {
    splitX = Math.min(0.95, splitX + 0.03);
    updateSplitUI();
  }
});

viewport.addEventListener("pointerdown", (e) => {
  if (draggingSplit) return;
  activePointerId = e.pointerId;
  lastX = e.clientX;
  lastY = e.clientY;
  viewport.setPointerCapture(e.pointerId);
  const [wx, wy] = screenToWorld(e.clientX, e.clientY);
  inspectAt(wx, wy);
});
viewport.addEventListener("pointermove", (e) => {
  if (draggingSplit) return;
  if (activePointerId === e.pointerId) {
    const dx = e.clientX - lastX;
    const dy = e.clientY - lastY;
    lastX = e.clientX;
    lastY = e.clientY;
    const rect = viewport.getBoundingClientRect();
    const worldPerPx = (2 * camScale) / Math.max(1, rect.height);
    camX -= dx * worldPerPx;
    camY += dy * worldPerPx;
  }
  const [wx, wy] = screenToWorld(e.clientX, e.clientY);
  inspectAt(wx, wy);
});
viewport.addEventListener("pointerup", (e) => {
  if (activePointerId === e.pointerId) activePointerId = null;
});
viewport.addEventListener("pointercancel", (e) => {
  if (activePointerId === e.pointerId) activePointerId = null;
});

viewport.addEventListener(
  "wheel",
  (e) => {
    e.preventDefault();
    const [wx0, wy0] = screenToWorld(e.clientX, e.clientY);
    const factor = Math.exp(e.deltaY * 0.0012);
    camScale = Math.min(4000, Math.max(1.2, camScale * factor));
    const [wx1, wy1] = screenToWorld(e.clientX, e.clientY);
    camX += wx0 - wx1;
    camY += wy0 - wy1;
    updateZoomLabel();
  },
  { passive: false },
);

window.addEventListener("keydown", (e) => {
  if (e.target.tagName === "INPUT" || e.target.tagName === "SELECT") return;
  if (e.key === "+" || e.key === "=") {
    camScale = Math.max(1.2, camScale * 0.85);
    updateZoomLabel();
  } else if (e.key === "-") {
    camScale = Math.min(4000, camScale * 1.18);
    updateZoomLabel();
  } else if (e.key === "0") {
    camX = 0;
    camY = 0;
    camScale = 14;
    updateZoomLabel();
  }
});

document.getElementById("left-mode").addEventListener("change", (e) => {
  leftMode = Number(e.target.value);
  updateSplitUI();
});
document.getElementById("right-mode").addEventListener("change", (e) => {
  rightMode = Number(e.target.value);
});
document.getElementById("edge-slider").addEventListener("input", (e) => {
  edgeAlpha = Number(e.target.value);
  document.getElementById("edge-val").textContent = edgeAlpha.toFixed(2);
});
document.getElementById("btn-reset").addEventListener("click", () => {
  camX = 0;
  camY = 0;
  camScale = 14;
  updateZoomLabel();
});
document.getElementById("btn-far").addEventListener("click", () => {
  camX = 5000;
  camY = -3200;
  camScale = 14;
  inspectAt(camX, camY);
});
document.getElementById("tex-upload").addEventListener("change", (e) => {
  const file = e.target.files?.[0];
  if (!file) return;
  const objUrl = URL.createObjectURL(file);
  const img = new Image();
  img.onload = () => {
    gl.bindTexture(gl.TEXTURE_2D, mainTex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, img);
    gl.generateMipmap(gl.TEXTURE_2D);
    URL.revokeObjectURL(objUrl);
  };
  img.onerror = () => {
    URL.revokeObjectURL(objUrl);
  };
  img.src = objUrl;
});

async function bootstrap() {
  try {
    const [glslResp, wasmResp] = await Promise.all([
      fetch("spectremap.glsl"),
      fetch("spectremap.wasm"),
    ]);
    if (!glslResp.ok || !wasmResp.ok) {
      throw new Error("Serve demo/ over HTTP (e.g. `python -m http.server -d demo`).");
    }
    glslLibText = await glslResp.text();
    const wasmBytes = await wasmResp.arrayBuffer();
    initGLResources();
    const { instance } = await WebAssembly.instantiate(wasmBytes);
    wasmApi = instance.exports;
    document.getElementById("wasm-status").textContent =
      `Wasm: ${(wasmBytes.byteLength / 1024).toFixed(1)} KB`;
    inspectAt(0.5, 0.5);
  } catch (err) {
    document.getElementById("wasm-status").textContent = "Load Error";
    showFallback(String(err.message || err));
  }
}

let frames = 0;
let lastFpsT = performance.now();
function frame() {
  if (glReady) {
    gl.uniform2f(uniforms.res, glCanvas.width, glCanvas.height);
    gl.uniform2f(uniforms.cam, camX, camY);
    gl.uniform1f(uniforms.scale, camScale);
    gl.uniform1f(uniforms.split, splitX);
    gl.uniform1i(uniforms.left, leftMode);
    gl.uniform1i(uniforms.right, rightMode);
    gl.uniform1f(uniforms.edge, edgeAlpha);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    drawOverlay();
  }
  frames++;
  const now = performance.now();
  if (now - lastFpsT > 500) {
    document.getElementById("fps-readout").textContent =
      `${Math.round((frames * 1000) / (now - lastFpsT))} FPS`;
    frames = 0;
    lastFpsT = now;
  }
  requestAnimationFrame(frame);
}

resize();
bootstrap();
requestAnimationFrame(frame);
