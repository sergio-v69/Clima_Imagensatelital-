// Trayectoria probable de núcleos convectivos (extrapolación experimental, no es pronóstico oficial).
// Método (inspirado en RDT de NWC SAF, ForTraCC de Vila et al. 2008 y TITAN):
// 1. Cada imagen del canal 13 se pasa a temperatura de brillo con la escala de colores de NOAA/STAR.
// 2. En cada uno de los 7 cuadros de la última hora se marcan los sistemas con topes bajo −52 °C (≥ 1500 km²).
// 3. Cada sistema del último cuadro se sigue hacia atrás por superposición de áreas; la pista se corta
//    si se une con otro, se parte o cambia de tamaño de golpe.
// 4. Su velocidad se mide de dos formas: recta del centro de masa a lo largo de la pista y correlación del
//    dibujo de los topes contra cada cuadro anterior (mediana). Si no coinciden, no se dibuja trayectoria.
// 5. El cono (≈ 90 %) se ensancha con el tiempo según el desacuerdo entre las dos medidas; llega a 1 h para
//    sistemas medianos y a 2 h para los grandes, que duran más (Wilson et al. 1998).
// Todo es determinista: las mismas imágenes dan siempre el mismo resultado.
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

  // --- Seguimiento de sistemas por solapamiento (como ForTraCC o TITAN) ---
  // Cada sistema frío (< −52 °C, al menos 80 px ≈ 1500 km²) del último cuadro se busca hacia atrás:
  // en cada cuadro anterior se elige el sistema que más se superpone con él. La pista se corta si
  // el solapamiento es chico, si se le une otro sistema grande o si el área salta de golpe
  // (partición o fusión), porque ahí el centro de masa se mueve sin que la tormenta se mueva.
  const UMBRAL = -52, MIN_AREA = 80;
  function objetosDe(T, W, Hh) {
    const r = celdas(T, W, Hh, UMBRAL, MIN_AREA);
    const porId = new Map(); r.lista.filter(c => c.area >= MIN_AREA).forEach(c => porId.set(c.id, c));
    return {porId, et: r.et};
  }
  function pistaHaciaAtras(c, obs, ts, W) {
    const pista = [{t: ts[ts.length - 1], c}];
    let cur = c, k1 = obs.length - 1, corte = null;
    for (let k = obs.length - 2; k >= 0; k--) {
      const etA = obs[k1].et, etB = obs[k].et, cnt = new Map();
      for (let y = cur.y0; y <= cur.y1; y++) for (let x = cur.x0; x <= cur.x1; x++) {
        const i = y * W + x; if (etA[i] !== cur.id) continue;
        const b = etB[i]; if (b >= 0) cnt.set(b, (cnt.get(b) || 0) + 1);
      }
      const cands = [...cnt].map(([id, n]) => ({o: obs[k].porId.get(id), n})).filter(z => z.o).sort((a, b) => b.n - a.n || a.o.id - b.o.id);
      if (!cands.length) { corte = 'nuevo'; break; }
      const best = cands[0];
      if (best.n / Math.min(best.o.area, cur.area) < 0.3) { corte = 'nuevo'; break; }
      if (cands.length > 1 && cands[1].o.area > 0.25 * best.o.area && cands[1].n > 0.3 * cands[1].o.area) { corte = 'fusion'; break; }
      const ra = cur.area / best.o.area;
      if (ra > 2.2 || ra < 0.45) { corte = 'salto'; break; }
      pista.push({t: ts[k], c: best.o}); cur = best.o; k1 = k;
    }
    return {pista: pista.reverse(), corte};
  }
  // Recta por mínimos cuadrados del centro de masa (ponderado por lo frío) contra el tiempo
  function recta(pista) {
    const n = pista.length; if (n < 4) return null;
    const t0 = pista[n - 1].t; let st = 0, sx = 0, sy = 0;
    for (const p of pista) { st += p.t - t0; sx += p.c.cx; sy += p.c.cy; }
    const tm = st / n, xm = sx / n, ym = sy / n; let stt = 0, stx = 0, sty = 0;
    for (const p of pista) { const d = p.t - t0 - tm; stt += d * d; stx += d * (p.c.cx - xm); sty += d * (p.c.cy - ym); }
    const vx = stx / stt, vy = sty / stt; let rss = 0;
    for (const p of pista) { const d = p.t - t0 - tm; rss += (p.c.cx - xm - vx * d) ** 2 + (p.c.cy - ym - vy * d) ** 2; }
    return {vx, vy, err: Math.sqrt(rss / (n - 2) / 2 / stt)}; // px/min
  }

  // Analiza los campos de temperatura. campos: [{min, T}] con min = minutos antes del último (0, 10, 20… 60)
  // rec: {x0, y0, W, H, IW, IH} recorte en píxeles de la imagen completa (IW × IH)
  // Todo es determinista: las mismas imágenes dan siempre el mismo resultado.
  function analizar(campos, rec, ref) {
    const fr = campos.slice().sort((a, b) => b.min - a.min); // del más viejo al último
    if (!fr.length || fr[fr.length - 1].min !== 0) return null;
    const actual = fr[fr.length - 1];
    const {W, H: Hh} = rec;
    const fr2 = (x, y) => [(rec.x0 + x + 0.5) / rec.IW, (rec.y0 + y + 0.5) / rec.IH];
    const kmPx = (() => { const a = fracALatLon(...fr2(W / 2, Hh / 2)), b = fracALatLon(...fr2(W / 2 + 1, Hh / 2)); return Math.hypot(...kmEN(a, b)); })();
    const obs = fr.map(f => objetosDe(f.T, W, Hh)), ts = fr.map(f => -f.min);
    const resultados = [];
    for (const c of [...obs[obs.length - 1].porId.values()].sort((a, b) => a.id - b.id)) {
      if (c.tmin > -60) continue; // sin topes realmente fríos no es una tormenta para seguir
      const p0 = fracALatLon(...fr2(c.cx, c.cy)); if (!p0) continue;
      const jx = kmEN(p0, fracALatLon(...fr2(c.cx + 1, c.cy))), jy = kmEN(p0, fracALatLon(...fr2(c.cx, c.cy + 1)));
      const aKmh = (vx, vy) => [(vx * jx[0] + vy * jy[0]) * 60, (vx * jx[1] + vy * jy[1]) * 60];
      const {pista, corte} = pistaHaciaAtras(c, obs, ts, W);
      const radio = Math.sqrt(c.area / Math.PI) * kmPx;
      const r = {id: c.id, lat: p0[0], lon: p0[1], frac: fr2(c.cx, c.cy), tmin: c.tmin, area: c.area * kmPx * kmPx, radio, borde: c.borde,
        n: pista.length, minutos: pista[pista.length - 1].t - pista[0].t};
      // 1) movimiento del centro de masa a lo largo de la pista
      const rc = recta(pista);
      // 2) movimiento del dibujo de los topes (correlación) contra cada cuadro anterior
      const est = [];
      for (let k = 0; k < fr.length - 1; k++) {
        const lag = fr[k].min; if (lag < 10) continue;
        const d = desplazamiento(actual.T, fr[k].T, W, Hh, c, Math.min(30, Math.ceil(0.5 * lag) + 2));
        if (!d || d.enBorde || d.calidad < 0.2) continue;
        est.push({vx: -d.ox / lag, vy: -d.oy / lag});
      }
      const med = a => { const b = a.slice().sort((x, y) => x - y), m = b.length >> 1; return b.length % 2 ? b[m] : (b[m - 1] + b[m]) / 2; };
      const cv = est.length >= 2 ? {vx: med(est.map(e => e.vx)), vy: med(est.map(e => e.vy))} : null;
      if (!rc || !cv) {
        Object.assign(r, {sinMov: true, motivo: pista.length < 4 ? (corte === 'nuevo' ? 'es nuevo, tiene menos de 30 min de historia' : 'se unió con otro o se partió hace poco') : 'no se pudo medir su movimiento'});
        resultados.push(r); continue;
      }
      const [ce, cn] = aKmh(rc.vx, rc.vy), [pe, pn] = aKmh(cv.vx, cv.vy);
      const ve = (ce + pe) / 2, vn = (cn + pn) / 2, vel = Math.hypot(ve, vn);
      const dif = Math.hypot(ce - pe, cn - pn);
      const disp = Math.sqrt(est.reduce((s, e) => { const [a, b] = aKmh(e.vx, e.vy); return s + (a - pe) ** 2 + (b - pn) ** 2; }, 0) / est.length);
      const k3 = pista.length >= 4 ? pista[pista.length - 1].c.area / pista[pista.length - 4].c.area : 1; // crecimiento en 30 min
      let confianza = 'baja', motivo = '';
      if (vel > 100) motivo = 'la velocidad medida no es creíble';
      else if (dif > Math.max(20, 0.5 * vel) || disp > 30) motivo = 'se está deformando (crece o se deshace de un lado)';
      else if (pista.length >= 5 && dif <= Math.max(12, 0.3 * vel) && disp <= 20 && k3 > 0.6 && k3 < 1.6 && !c.borde) confianza = 'alta';
      else confianza = 'media';
      const sig = Math.max(dif / 2, disp / 2, 0.25 * vel, 6) * (confianza === 'media' ? 1.3 : 1); // km/h
      Object.assign(r, {ve, vn, vel, sig, rumbo: rumbo(ve, vn), confianza, dif, disp, crec: k3,
        horizonte: c.area * kmPx * kmPx >= 20000 ? 2 : 1});
      if (confianza === 'baja') Object.assign(r, {sinMov: true, motivo});
      else if (ref) Object.assign(r, probabilidad(r, ref));
      resultados.push(r);
    }
    return {celdas: resultados, kmPx, ciudad: ref ? llegada(actual.T, rec, ref, resultados) : null};
  }

  // ¿Llegan topes fríos a la ciudad? Se mueve todo el campo del último cuadro con la velocidad de los
  // sistemas cercanos que se pudieron seguir bien (con su incertidumbre) y se mira, aguas arriba de la ciudad,
  // si hay topes bajo el umbral. Muestras fijas: el resultado no cambia de una vez a otra.
  function llegada(T, rec, ref, cs, umbral = UMBRAL) {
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
    // solo sistemas seguidos con confianza media o alta, pesados por tamaño y cercanía a la ciudad
    const pool = cs.filter(c => !c.sinMov)
      .map(c => ({c, d: Math.hypot(...kmEN([ref.lat, ref.lon], [c.lat, c.lon]))})).filter(z => z.d < 600);
    if (!pool.length) return {ahora, prob: null, eta: null, horizonte: 0};
    let sw = 0, e = 0, n = 0;
    const pesos = pool.map(({c, d}) => (c.confianza === 'alta' ? 1 : 0.6) * Math.sqrt(c.area) / (1 + (d / 150) ** 2));
    pool.forEach(({c}, i) => { sw += pesos[i]; e += c.ve * pesos[i]; n += c.vn * pesos[i]; });
    e /= sw; n /= sw;
    let va = 0, s2 = 0;
    pool.forEach(({c}, i) => { va += pesos[i] * ((c.ve - e) ** 2 + (c.vn - n) ** 2) / 2; s2 += pesos[i] * c.sig * c.sig; });
    const sig = Math.sqrt(va / sw + s2 / sw);
    // horizonte: 2 h si lo domina un sistema grande; si no, 1 h (las tormentas chicas duran poco)
    const grande = pool.reduce((a, {c}, i) => a + (c.horizonte === 2 ? pesos[i] : 0), 0) / sw > 0.5;
    const hz = grande ? 120 : 60;
    // muestras fijas de velocidad sobre una grilla (cuadratura determinista de una normal)
    const muestras = [];
    for (let i = 0; i < 13; i++) for (let j = 0; j < 13; j++) {
      const a = -2.5 + 5 * i / 12, b = -2.5 + 5 * j / 12; muestras.push([a, b, Math.exp(-(a * a + b * b) / 2)]);
    }
    let pt = 0, si = 0; const etas = [];
    for (const [a, b, w] of muestras) {
      pt += w;
      const ve = e + sig * a, vn = n + sig * b;
      for (let t = 5; t <= hz; t += 5) {
        const [dx, dy] = aPx(ve * t / 60, vn * t / 60), v = frio(px - dx, py - dy);
        if (v === null) break;
        if (v) { si += w; etas.push([t, w]); break; }
      }
    }
    etas.sort((a, b) => a[0] - b[0]);
    let acc = 0, eta = null; for (const [t, w] of etas) { acc += w; if (acc >= si / 2) { eta = t; break; } }
    return {ahora, prob: si / pt, eta, ve: e, vn: n, vel: Math.hypot(e, n), rumbo: rumbo(e, n), sig, horizonte: hz / 60};
  }

  // Probabilidad de que el sistema pase sobre un punto dentro de su horizonte (1 o 2 h), con muestras fijas
  function probabilidad(r, ref) {
    const radio = Math.max(15, Math.min(r.radio * 0.7, 60));
    const [rx, ry] = kmEN([r.lat, r.lon], [ref.lat, ref.lon]);
    if (Math.hypot(rx, ry) <= radio) return {prob: 1, ahora: true, eta: 0};
    const hz = r.horizonte || 1, N = 41; let si = 0, tot = 0; const etas = [];
    for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
      const a = -3 + 6 * i / (N - 1), b = -3 + 6 * j / (N - 1), w = Math.exp(-(a * a + b * b) / 2); tot += w;
      const ve = r.ve + r.sig * a, vn = r.vn + r.sig * b, v2 = ve * ve + vn * vn;
      const t = v2 > 0 ? Math.max(0, Math.min(hz, (rx * ve + ry * vn) / v2)) : 0;
      if (Math.hypot(rx - ve * t, ry - vn * t) <= radio) {
        si += w;
        const bb = rx * ve + ry * vn, c = rx * rx + ry * ry - radio * radio, disc = bb * bb - v2 * c;
        etas.push([disc > 0 ? (bb - Math.sqrt(disc)) / v2 : t, w]);
      }
    }
    etas.sort((a, b) => a[0] - b[0]);
    let acc = 0, eta = null; for (const [t, w] of etas) { acc += w; if (acc >= si / 2) { eta = t * 60; break; } }
    return {prob: si / tot, ahora: false, eta};
  }

  // Contorno del cono (lat, lon) hasta el horizonte (1 o 2 h). Medio ancho = 1,65 σ (≈ 90 %), con
  // σ(t)² = (8 km)² + (σv · t)²: la incertidumbre crece con el tiempo de anticipación.
  function cono(r) {
    const hz = r.horizonte || 1;
    const w0 = Math.min(0.4 * r.radio, 25);
    const ancho = t => w0 + 1.65 * Math.sqrt(64 + (r.sig * t) ** 2);
    const pts = [];
    if (r.vel < 5) { // casi quieto: un círculo
      for (let a = 0; a < 360; a += 15) pts.push(mover([r.lat, r.lon], ancho(hz) * Math.sin(a * rad), ancho(hz) * Math.cos(a * rad)));
      return {borde: pts, eje: [[r.lat, r.lon]], marcas: []};
    }
    const ue = r.ve / r.vel, un = r.vn / r.vel, ne = -un, nn = ue; // dirección y normal (izquierda)
    const centro = t => mover([r.lat, r.lon], r.ve * t, r.vn * t);
    const izq = [], der = [], pasos = 6 * hz;
    for (let k = 0; k <= pasos; k++) {
      const t = k / 6, c = centro(t), w = ancho(t);
      izq.push(mover(c, ne * w, nn * w)); der.push(mover(c, -ne * w, -nn * w));
    }
    const fin = centro(hz), wf = ancho(hz), tapa = [];
    for (let a = 10; a < 180; a += 10) {
      const ang = a * rad, ce = Math.cos(ang), se = Math.sin(ang);
      tapa.push(mover(fin, (ne * ce + ue * se) * wf, (nn * ce + un * se) * wf));
    }
    const ini = [], w00 = ancho(0);
    for (let a = 10; a < 180; a += 10) {
      const ang = a * rad, ce = Math.cos(ang), se = Math.sin(ang);
      ini.push(mover([r.lat, r.lon], (-ne * ce - ue * se) * w00, (-nn * ce - un * se) * w00));
    }
    const marcas = hz === 2 ? [centro(1), centro(2)] : [centro(1)];
    return {borde: [...izq, ...tapa, ...der.reverse(), ...ini], eje: [[r.lat, r.lon], centro(hz)], marcas};
  }

  G.Tray = {seguir: pistaHaciaAtras, recta, nucleos, latLonAFrac, fracALatLon, campoTemp, celdas, desplazamiento, analizar, probabilidad, cono, rumbo, kmEN};
})(typeof window !== 'undefined' ? window : globalThis);
