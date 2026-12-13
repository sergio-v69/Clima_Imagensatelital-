// Trayectoria probable de núcleos convectivos (extrapolación experimental, no es pronóstico oficial).
// Método: se pasa cada imagen del canal 13 a temperatura de brillo con la escala de colores de NOAA/STAR,
// se buscan los núcleos fríos (topes bajo −52 °C) en el último cuadro y se mide cuánto se movió cada uno
// comparándolo con los cuadros de 20, 30, 40 y 60 minutos antes (correlación de la zona fría).
// La velocidad media se extrapola 2 horas y la dispersión entre las mediciones da el ancho del cono.
(function (G) {
  'use strict';
  // --- Proyección geoestacionaria del GOES-19 (75,2° O) y recorte del sector SSA de STAR ---
  const REQ = 6378137, RPOL = 6356752.31414, H = 42164160, L0 = -75.2 * Math.PI / 180;
  const E2 = 1 - (RPOL * RPOL) / (REQ * REQ), K = (REQ * REQ) / (RPOL * RPOL);
  const X0 = -0.0525042, Y0 = -0.0362042, WS = 0.2014, HS = 0.2014 * 0.6;
  const rad = Math.PI / 180;
  function latLonAFrac(lat, lon) {
    const p = lat * rad, l = lon * rad;
    const pc = Math.atan(Math.tan(p) / K);
    const rc = RPOL / Math.sqrt(1 - E2 * Math.cos(pc) ** 2);
    const sx = H - rc * Math.cos(pc) * Math.cos(l - L0), sy = -rc * Math.cos(pc) * Math.sin(l - L0), sz = rc * Math.sin(pc);
    const x = Math.asin(-sy / Math.hypot(sx, sy, sz)), y = Math.atan(sz / sx);
    return [(x - X0) / WS, (Y0 - y) / HS];
  }
  function fracALatLon(fx, fy) {
    const x = X0 + fx * WS, y = Y0 - fy * HS;
    const cx = Math.cos(x), sx_ = Math.sin(x), cy = Math.cos(y), sy_ = Math.sin(y);
    const a = sx_ * sx_ + cx * cx * (cy * cy + K * sy_ * sy_), b = -2 * H * cx * cy, c = H * H - REQ * REQ;
    const disc = b * b - 4 * a * c;
    if (disc < 0) return null;
    const rs = (-b - Math.sqrt(disc)) / (2 * a);
    const px = rs * cx * cy, py = -rs * sx_, pz = rs * cx * sy_;
    return [Math.atan(K * pz / Math.hypot(H - px, py)) / rad, (L0 - Math.atan(py / (H - px))) / rad];
  }
  const KM = 111.2;
  // km al este y al norte entre dos puntos cercanos
  const kmEN = (a, b) => [(b[1] - a[1]) * KM * Math.cos(((a[0] + b[0]) / 2) * rad), (b[0] - a[0]) * KM];
  const mover = (p, e, n) => [p[0] + n / KM, p[1] + e / (KM * Math.cos(p[0] * rad))];

  // --- Colores del canal 13 (escala de NOAA/STAR, la misma de la barra) ---
  // Tramo de colores, de −79,6 a −33,7 °C
  const COLOR = [[-79.6, [4, 0, 0]], [-70.7, [255, 0, 0]], [-60.6, [255, 255, 0]], [-51.1, [0, 255, 0]], [-40.9, [0, 0, 115]], [-33.7, [0, 255, 255]]];
  const MUESTRAS = (() => {
    const m = [];
    for (let s = 0; s < COLOR.length - 1; s++) {
      const [t0, c0] = COLOR[s], [t1, c1] = COLOR[s + 1];
      for (let k = 0; k < 40; k++) { const f = k / 40; m.push([t0 + (t1 - t0) * f, c0.map((v, j) => v + (c1[j] - v) * f)]); }
    }
    m.push(COLOR[COLOR.length - 1]);
    return m;
  })();
  let LUTC = null;
  function lutColor() {
    LUTC = new Float32Array(32768);
    for (let r = 0; r < 32; r++) for (let g = 0; g < 32; g++) for (let b = 0; b < 32; b++) {
      const R = r * 8 + 4, Gg = g * 8 + 4, B = b * 8 + 4;
      let mej = 0, dm = 1e9;
      for (const [t, c] of MUESTRAS) { const d = (R - c[0]) ** 2 + (Gg - c[1]) ** 2 + (B - c[2]) ** 2; if (d < dm) { dm = d; mej = t; } }
      LUTC[(r << 10) | (g << 5) | b] = mej;
    }
  }
  // Temperatura del gris: puede ser frío (rampa blanco→negro de −92 a −80 °C) o tibio (gris de −33 °C hacia arriba).
  const grisFrio = v => -92.4 + (255 - v) / 255 * 12.5;
  const grisTibio = v => v >= 125 ? -33 + (190 - v) / 65 * 33 : (125 - v) / 125 * 63;

  // RGBA (ImageData.data) → temperatura en °C, suavizada 3×3
  function campoTemp(data, W, Hh) {
    if (!LUTC) lutColor();
    const n = W * Hh, T = new Float32Array(n), tipo = new Uint8Array(n), nucleo = new Uint8Array(n), gv = new Uint8Array(n), claro = new Uint8Array(n);
    for (let i = 0; i < n; i++) {
      const r = data[i * 4], g = data[i * 4 + 1], b = data[i * 4 + 2];
      const mx = Math.max(r, g, b), mn = Math.min(r, g, b);
      if (mx - mn > 40) {        // color: escala saturada
        T[i] = LUTC[(r >> 3) << 10 | (g >> 3) << 5 | b >> 3];
        if (T[i] < -74) nucleo[i] = 1;  // rojo muy oscuro: limita con la rampa gris fría
      } else {
        const v = (r + g + b) / 3;
        gv[i] = v;
        if (v > 205) claro[i] = 1;      // blanco: tope muy frío o línea de límites del mapa
        else tipo[i] = 1;               // gris ambiguo
      }
    }
    // Las líneas de límites de NOAA son blancas y de 1 o 2 px: solo cuenta como tope frío el blanco
    // que forma una mancha (apertura 3×3); el resto es línea y toma la temperatura de sus vecinos.
    const blanco = dilatar(erosionar(claro, W, Hh), W, Hh, 1);
    // y además la mancha blanca tiene que estar dentro de una tormenta: a menos de 6 px de rojo intenso
    const rojo = new Uint8Array(n);
    for (let i = 0; i < n; i++) rojo[i] = !claro[i] && !tipo[i] && T[i] < -68 ? 1 : 0;
    soloConVecino(blanco, dilatar(rojo, W, Hh, 6), W, Hh);
    for (let i = 0; i < n; i++) if (claro[i]) {
      if (blanco[i]) { T[i] = grisFrio(gv[i]); nucleo[i] = 1; } else tipo[i] = 2;
    }
    // el borde suavizado de la línea (gris mezclado con el color de abajo) también se rellena
    const linea = new Uint8Array(n);
    for (let i = 0; i < n; i++) linea[i] = tipo[i] === 2 ? 1 : 0;
    const franja = dilatar(linea, W, Hh, 1);
    for (let i = 0; i < n; i++) if (franja[i] && !blanco[i]) { tipo[i] = 2; nucleo[i] = 0; }
    // un gris es frío solo si tiene cerca (3 px) rojo muy oscuro o blanco: así el halo oscuro
    // que deja el JPEG en el borde de las manchas de color no pasa por tope frío
    const cerca = dilatar(nucleo, W, Hh, 3);
    for (let i = 0; i < n; i++) if (tipo[i] === 1) T[i] = cerca[i] ? grisFrio(gv[i]) : grisTibio(gv[i]);
    rellenarLineas(T, tipo, W, Hh);
    return suavizar(T, W, Hh);
  }
  // Borra de m las manchas (8-conexas) que no tocan ningún píxel marcado en ok
  function soloConVecino(m, ok, W, Hh) {
    const visto = new Uint8Array(m.length), pila = [], comp = [];
    for (let i = 0; i < m.length; i++) {
      if (!m[i] || visto[i]) continue;
      let toca = false; comp.length = 0; pila.push(i); visto[i] = 1;
      while (pila.length) {
        const j = pila.pop(), x = j % W, y = (j - x) / W; comp.push(j); if (ok[j]) toca = true;
        for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
          const xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= W || yy >= Hh) continue;
          const k = yy * W + xx; if (m[k] && !visto[k]) { visto[k] = 1; pila.push(k); }
        }
      }
      if (!toca) for (const j of comp) m[j] = 0;
    }
  }
  function erosionar(m, W, Hh) {
    const o = new Uint8Array(m.length);
    for (let y = 1; y < Hh - 1; y++) for (let x = 1; x < W - 1; x++) {
      let v = 1;
      for (let dy = -1; dy <= 1 && v; dy++) for (let dx = -1; dx <= 1 && v; dx++) v = m[(y + dy) * W + x + dx];
      o[y * W + x] = v;
    }
    return o;
  }
  function rellenarLineas(T, tipo, W, Hh) {
    for (let vuelta = 0; vuelta < 4; vuelta++) {
      let quedan = 0;
      const nuevo = [];
      for (let i = 0; i < T.length; i++) {
        if (tipo[i] !== 2) continue;
        const x = i % W, y = (i - x) / W;
        let s = 0, c = 0;
        for (let dy = -2; dy <= 2; dy++) for (let dx = -2; dx <= 2; dx++) {
          const xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= W || yy >= Hh) continue;
          const k = yy * W + xx; if (tipo[k] !== 2) { s += T[k]; c++; }
        }
        if (c) nuevo.push(i, s / c); else quedan++;
      }
      for (let k = 0; k < nuevo.length; k += 2) { T[nuevo[k]] = nuevo[k + 1]; tipo[nuevo[k]] = 0; }
      if (!quedan) return;
    }
    for (let i = 0; i < T.length; i++) if (tipo[i] === 2) T[i] = 0;
  }
  function dilatar(m, W, Hh, r) {
    const a = new Uint8Array(m.length), o = new Uint8Array(m.length);
    for (let y = 0; y < Hh; y++) for (let x = 0; x < W; x++) {
      let v = 0; for (let k = Math.max(0, x - r); k <= Math.min(W - 1, x + r) && !v; k++) v = m[y * W + k]; a[y * W + x] = v;
    }
    for (let y = 0; y < Hh; y++) for (let x = 0; x < W; x++) {
      let v = 0; for (let k = Math.max(0, y - r); k <= Math.min(Hh - 1, y + r) && !v; k++) v = a[k * W + x]; o[y * W + x] = v;
    }
    return o;
  }
  function suavizar(T, W, Hh) {
    const o = new Float32Array(T.length);
    for (let y = 0; y < Hh; y++) for (let x = 0; x < W; x++) {
      let s = 0, c = 0;
      for (let dy = -1; dy <= 1; dy++) { const yy = y + dy; if (yy < 0 || yy >= Hh) continue; for (let dx = -1; dx <= 1; dx++) { const xx = x + dx; if (xx < 0 || xx >= W) continue; s += T[yy * W + xx]; c++; } }
      o[y * W + x] = s / c;
    }
    return o;
  }

  // --- Núcleos fríos: zonas conectadas bajo el umbral ---
  function celdas(T, W, Hh, umbral = -52, minArea = 25) {
    const n = W * Hh, et = new Int32Array(n).fill(-1), lista = [], pila = [];
    for (let i = 0; i < n; i++) {
      if (et[i] !== -1 || T[i] > umbral) continue;
      const id = lista.length, c = {id, area: 0, sx: 0, sy: 0, sw: 0, tmin: 99, x0: W, y0: Hh, x1: 0, y1: 0, borde: false};
      et[i] = id; pila.push(i);
      while (pila.length) {
        const j = pila.pop(), x = j % W, y = (j - x) / W, w = umbral - T[j] + 1;
        c.area++; c.sx += x * w; c.sy += y * w; c.sw += w; if (T[j] < c.tmin) c.tmin = T[j];
        if (x < c.x0) c.x0 = x; if (x > c.x1) c.x1 = x; if (y < c.y0) c.y0 = y; if (y > c.y1) c.y1 = y;
        if (x === 0 || y === 0 || x === W - 1 || y === Hh - 1) c.borde = true;
        for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
          const xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= W || yy >= Hh) continue;
          const k = yy * W + xx; if (et[k] === -1 && T[k] <= umbral) { et[k] = id; pila.push(k); }
        }
      }
      lista.push(c);
    }
    // descarta motas: menos de 60 px solo cuentan si son muy frías
    return {lista: lista.filter(c => c.area >= 60 || c.area >= minArea && c.tmin < -70).map(c => Object.assign(c, {cx: c.sx / c.sw, cy: c.sy / c.sw})), et};
  }

  // Un sistema grande (por ejemplo un complejo convectivo) se parte en sus núcleos bajo −65 °C,
  // para seguir cada uno; si no se parte en al menos dos, se sigue entero.
  function nucleos(T, W, Hh) {
    const a = celdas(T, W, Hh, -52), b = celdas(T, W, Hh, -65), hijos = new Map();
    for (const h of b.lista) {
      const k = Math.round(h.cy) * W + Math.round(h.cx), p = a.et[k];
      if (p == null || p < 0) continue;
      if (!hijos.has(p)) hijos.set(p, []);
      hijos.get(p).push(h);
    }
    const out = [];
    for (const c of a.lista) {
      const hs = hijos.get(c.id) || [];
      if (c.area > 1500 && hs.length >= 2) out.push(...hs.map(h => Object.assign(h, {borde: h.borde || c.borde && tocaBorde(h, W, Hh)})));
      else out.push(c);
    }
    return out;
  }
  const tocaBorde = (h, W, Hh) => h.x0 <= 1 || h.y0 <= 1 || h.x1 >= W - 2 || h.y1 >= Hh - 2;

  // --- Desplazamiento de una zona entre dos cuadros (suma de diferencias al cuadrado) ---
  const recorte = t => t < -85 ? -85 : t > -30 ? -30 : t;
  function desplazamiento(Tc, Tp, W, Hh, c, D) {
    const m = 5, x0 = Math.max(0, c.x0 - m), x1 = Math.min(W - 1, c.x1 + m), y0 = Math.max(0, c.y0 - m), y1 = Math.min(Hh - 1, c.y1 + m);
    const area = (x1 - x0 + 1) * (y1 - y0 + 1), paso = Math.max(1, Math.ceil(Math.sqrt(area / 900)));
    const pts = [];
    for (let y = y0; y <= y1; y += paso) for (let x = x0; x <= x1; x += paso) pts.push(x, y, recorte(Tc[y * W + x]));
    const np = pts.length / 3, lado = 2 * D + 1, S = new Float64Array(lado * lado).fill(Infinity);
    for (let oy = -D; oy <= D; oy++) for (let ox = -D; ox <= D; ox++) {
      let s = 0, k = 0;
      for (let p = 0; p < pts.length; p += 3) {
        const xx = pts[p] + ox, yy = pts[p + 1] + oy;
        if (xx < 0 || yy < 0 || xx >= W || yy >= Hh) continue;
        const d = pts[p + 2] - recorte(Tp[yy * W + xx]); s += d * d; k++;
      }
      if (k >= np * 0.7) S[(oy + D) * lado + ox + D] = s / k;
    }
    let mi = -1, mv = Infinity;
    for (let i = 0; i < S.length; i++) if (S[i] < mv) { mv = S[i]; mi = i; }
    if (mi < 0) return null;
    const bx = mi % lado, by = (mi - bx) / lado;
    const fino = (a, b, cc) => { const den = a - 2 * b + cc; return isFinite(den) && den > 0 ? Math.max(-0.5, Math.min(0.5, (a - cc) / (2 * den))) : 0; };
    const sx = bx > 0 && bx < lado - 1 ? fino(S[by * lado + bx - 1], mv, S[by * lado + bx + 1]) : 0;
    const sy = by > 0 && by < lado - 1 ? fino(S[(by - 1) * lado + bx], mv, S[(by + 1) * lado + bx]) : 0;
    const fin = Array.from(S).filter(isFinite).sort((a, b) => a - b), med = fin[fin.length >> 1] || 1;
    const enBorde = bx === 0 || by === 0 || bx === lado - 1 || by === lado - 1;
    return {ox: bx - D + sx, oy: by - D + sy, calidad: Math.max(0, 1 - mv / med), enBorde, error: Math.sqrt(mv)};
  }

  const RUMBOS = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSO', 'SO', 'OSO', 'O', 'ONO', 'NO', 'NNO'];
  const rumbo = (e, n) => RUMBOS[Math.round(((Math.atan2(e, n) / rad) + 360) % 360 / 22.5) % 16];

  // Analiza los campos de temperatura. campos: [{min, T}] con min = minutos antes del último (0, 20, 30…)
  // rec: {x0, y0, W, H, IW, IH} recorte en píxeles de la imagen completa (IW × IH)
  function analizar(campos, rec, ref) {
    const actual = campos.find(c => c.min === 0);
    if (!actual) return null;
    const {W, H: Hh} = rec;
    const fr = (x, y) => [(rec.x0 + x + 0.5) / rec.IW, (rec.y0 + y + 0.5) / rec.IH];
    const lista = nucleos(actual.T, W, Hh);
    const kmPx = (() => { const a = fracALatLon(...fr(W / 2, Hh / 2)), b = fracALatLon(...fr(W / 2 + 1, Hh / 2)); return Math.hypot(...kmEN(a, b)); })();
    const resultados = [];
    for (const c of lista) {
      const p0 = fracALatLon(...fr(c.cx, c.cy));
      if (!p0) continue;
      // km por píxel en este punto (este y norte)
      const pe = fracALatLon(...fr(c.cx + 1, c.cy)), ps = fracALatLon(...fr(c.cx, c.cy + 1));
      const jx = kmEN(p0, pe), jy = kmEN(p0, ps);
      const est = [];
      for (const ant of campos) {
        if (!ant.min) continue;
        const D = Math.min(30, Math.ceil(0.5 * ant.min) + 2);
        const d = desplazamiento(actual.T, ant.T, W, Hh, c, D);
        if (!d || d.enBorde || d.calidad < 0.2) continue;
        // la zona estaba en (x + o) hace ant.min minutos: se movió −o
        const vx = -d.ox / ant.min * 60, vy = -d.oy / ant.min * 60; // px/h
        est.push({min: ant.min, e: vx * jx[0] + vy * jy[0], n: vx * jx[1] + vy * jy[1], q: d.calidad});
      }
      const radio = Math.sqrt(c.area / Math.PI) * kmPx;
      const r = {id: c.id, lat: p0[0], lon: p0[1], frac: fr(c.cx, c.cy), tmin: c.tmin, area: c.area * kmPx * kmPx, radio, borde: c.borde, n: est.length};
      if (!est.length) { r.sinMov = true; resultados.push(r); continue; }
      let sw = 0, e = 0, nn = 0;
      for (const s of est) { const w = s.q * s.min; sw += w; e += s.e * w; nn += s.n * w; }
      e /= sw; nn /= sw;
      let va = 0; for (const s of est) va += s.q * s.min * ((s.e - e) ** 2 + (s.n - nn) ** 2);
      const disp = est.length > 1 ? Math.sqrt(va / sw / 2) : 0.4 * Math.hypot(e, nn) + 6;
      const vel = Math.hypot(e, nn);
      const sig = Math.sqrt(disp * disp + (0.15 * vel) ** 2 + 16); // km/h, con un piso
      const q = est.reduce((a, s) => a + s.q, 0) / est.length;
      const rel = disp / Math.max(vel, 10);
      Object.assign(r, {ve: e, vn: nn, vel, sig, rumbo: rumbo(e, nn), calidad: q,
        confianza: est.length >= 3 && rel < 0.3 && q > 0.45 ? 'alta' : (rel < 0.6 && q > 0.3 ? 'media' : 'baja')});
      if (ref) Object.assign(r, probabilidad(r, ref));
      resultados.push(r);
    }
    return {celdas: resultados, kmPx, ciudad: ref ? llegada(actual.T, rec, ref, resultados) : null};
  }

  // ¿Llegan topes fríos a la ciudad? Se mueve todo el campo del último cuadro con la velocidad de los
  // núcleos cercanos (con su incertidumbre) y se mira, aguas arriba de la ciudad, si hay topes bajo el umbral.
  function llegada(T, rec, ref, cs, umbral = -52) {
    const {W, H: Hh} = rec;
    const f = latLonAFrac(ref.lat, ref.lon); if (!f) return null;
    const px = f[0] * rec.IW - rec.x0 - 0.5, py = f[1] * rec.IH - rec.y0 - 0.5;
    const fr = (x, y) => [(rec.x0 + x + 0.5) / rec.IW, (rec.y0 + y + 0.5) / rec.IH];
    const p0 = fracALatLon(...fr(px, py)), jx = kmEN(p0, fracALatLon(...fr(px + 1, py))), jy = kmEN(p0, fracALatLon(...fr(px, py + 1)));
    const det = jx[0] * jy[1] - jy[0] * jx[1];
    const aPx = (e, n) => [(e * jy[1] - n * jy[0]) / det, (n * jx[0] - e * jx[1]) / det];
    const rPx = Math.max(1, Math.round(10 / Math.hypot(...jx)));
    const frio = (x, y) => { // algún píxel bajo el umbral a menos de 10 km; null si cae fuera de la zona
      const cx = Math.round(x), cy = Math.round(y);
      if (cx < 0 || cy < 0 || cx >= W || cy >= Hh) return null;
      for (let dy = -rPx; dy <= rPx; dy++) for (let dx = -rPx; dx <= rPx; dx++) {
        if (dx * dx + dy * dy > rPx * rPx) continue;
        const xx = cx + dx, yy = cy + dy; if (xx < 0 || yy < 0 || xx >= W || yy >= Hh) continue;
        if (T[yy * W + xx] <= umbral) return true;
      }
      return false;
    };
    const ahora = !!frio(px, py);
    // velocidad: núcleos con movimiento medido, pesados por tamaño, calidad y cercanía a la ciudad
    let sw = 0, e = 0, n = 0;
    const usados = cs.filter(c => !c.sinMov && c.confianza !== 'baja');
    const pool = usados.length ? usados : cs.filter(c => !c.sinMov);
    if (!pool.length) return {ahora, prob: ahora ? 1 : null, eta: ahora ? 0 : null};
    const pesos = pool.map(c => { const d = Math.hypot(...kmEN([ref.lat, ref.lon], [c.lat, c.lon])); return c.calidad * Math.sqrt(c.area) / (1 + (d / 150) ** 2); });
    pool.forEach((c, i) => { sw += pesos[i]; e += c.ve * pesos[i]; n += c.vn * pesos[i]; });
    e /= sw; n /= sw;
    let va = 0, s2 = 0;
    pool.forEach((c, i) => { va += pesos[i] * ((c.ve - e) ** 2 + (c.vn - n) ** 2) / 2; s2 += pesos[i] * c.sig * c.sig; });
    const sig = Math.sqrt(va / sw + s2 / sw);
    let semilla = 777; const azar = () => (semilla = (semilla * 16807) % 2147483647) / 2147483647;
    const gauss = () => Math.sqrt(-2 * Math.log(azar() + 1e-12)) * Math.cos(2 * Math.PI * azar());
    const N = 300, etas = []; let si = 0, fuera = 0;
    for (let k = 0; k < N; k++) {
      const ve = e + sig * gauss(), vn = n + sig * gauss();
      for (let t = 5; t <= 120; t += 5) {
        const [dx, dy] = aPx(ve * t / 60, vn * t / 60), v = frio(px - dx, py - dy);
        if (v === null) { fuera++; break; }
        if (v) { si++; etas.push(t); break; }
      }
    }
    etas.sort((a, b) => a - b);
    return {ahora, prob: si / N, eta: etas.length ? etas[etas.length >> 1] : null, fuera: fuera / N,
      ve: e, vn: n, vel: Math.hypot(e, n), rumbo: rumbo(e, n), sig};
  }

  // Probabilidad de que el núcleo pase sobre un punto en las próximas 2 h (si se mantiene), por Monte Carlo
  function probabilidad(r, ref) {
    const radio = Math.max(15, Math.min(r.radio * 0.7, 60));
    const [rx, ry] = kmEN([r.lat, r.lon], [ref.lat, ref.lon]);
    if (Math.hypot(rx, ry) <= radio) return {prob: 1, ahora: true, eta: 0};
    let si = 0; const etas = [];
    let semilla = 12345; const azar = () => (semilla = (semilla * 16807) % 2147483647) / 2147483647;
    const gauss = () => Math.sqrt(-2 * Math.log(azar() + 1e-12)) * Math.cos(2 * Math.PI * azar());
    const N = 600;
    for (let k = 0; k < N; k++) {
      const ve = r.ve + r.sig * gauss(), vn = r.vn + r.sig * gauss(), v2 = ve * ve + vn * vn;
      const t = v2 > 0 ? Math.max(0, Math.min(2, (rx * ve + ry * vn) / v2)) : 0;
      const dx = rx - ve * t, dy = ry - vn * t;
      if (Math.hypot(dx, dy) <= radio) {
        si++;
        // momento en que entra al radio
        const b = rx * ve + ry * vn, c = rx * rx + ry * ry - radio * radio, disc = b * b - v2 * c;
        etas.push(disc > 0 ? (b - Math.sqrt(disc)) / v2 : t);
      }
    }
    etas.sort((a, b) => a - b);
    return {prob: si / N, ahora: false, eta: etas.length ? etas[etas.length >> 1] * 60 : null};
  }

  // Contorno del cono (lat, lon) de 0 a 2 h: el ancho crece con la incertidumbre de la velocidad
  function cono(r) {
    const w0 = Math.min(0.5 * r.radio, 30) + 5;
    const ancho = t => w0 + r.sig * t;
    const pts = [];
    if (r.vel < 5) { // casi quieto: un círculo
      for (let a = 0; a < 360; a += 15) pts.push(mover([r.lat, r.lon], ancho(2) * Math.sin(a * rad), ancho(2) * Math.cos(a * rad)));
      return {borde: pts, eje: [[r.lat, r.lon]], marcas: []};
    }
    const ue = r.ve / r.vel, un = r.vn / r.vel, ne = -un, nn = ue; // dirección y normal (izquierda)
    const centro = t => mover([r.lat, r.lon], r.ve * t, r.vn * t);
    const izq = [], der = [];
    for (let k = 0; k <= 12; k++) {
      const t = k / 6, c = centro(t), w = ancho(t);
      izq.push(mover(c, ne * w, nn * w)); der.push(mover(c, -ne * w, -nn * w));
    }
    const fin = centro(2), wf = ancho(2), tapa = [];
    for (let a = 10; a < 180; a += 10) {
      const ang = a * rad, ce = Math.cos(ang), se = Math.sin(ang);
      tapa.push(mover(fin, (ne * ce + ue * se) * wf, (nn * ce + un * se) * wf));
    }
    const ini = [];
    for (let a = 10; a < 180; a += 10) {
      const ang = a * rad, ce = Math.cos(ang), se = Math.sin(ang);
      ini.push(mover([r.lat, r.lon], (-ne * ce - ue * se) * w0, (-nn * ce - un * se) * w0));
    }
    return {borde: [...izq, ...tapa, ...der.reverse(), ...ini], eje: [[r.lat, r.lon], centro(2)], marcas: [centro(1), centro(2)]};
  }

  G.Tray = {nucleos, latLonAFrac, fracALatLon, campoTemp, celdas, desplazamiento, analizar, probabilidad, cono, rumbo, kmEN};
})(typeof window !== 'undefined' ? window : globalThis);
