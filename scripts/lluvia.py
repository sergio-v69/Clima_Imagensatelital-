#!/usr/bin/env python3
"""Lluvia estimada por el GOES-19 (NOAA Enterprise Rain Rate, RRQPE) pasada a imágenes PNG
con la misma geometría que el sector SSA de NOAA/STAR que usa la app, para superponerlas.

Uso: python3 scripts/lluvia.py CARPETA
En CARPETA quedan {sello}_1800.png y {sello}_3600.png (sello = AAAADDDHHMM, el mismo de STAR)
de las últimas 6 horas e index.json con la lista. Lo corre .github/workflows/lluvia.yml cada
5 minutos y publica la carpeta en la rama «lluvia».
Datos: NOAA Open Data Dissemination, bucket noaa-enterprise-rainrate-pds (dominio público).
"""
import io, json, os, re, sys, urllib.request
from datetime import datetime, timedelta, timezone
import numpy as np
import netCDF4
from PIL import Image

BUCKET = 'https://noaa-enterprise-rainrate-pds.s3.amazonaws.com'
PREF = 'G19/ABI-L2-FLDK-RRQPE-AWIPS'
HORAS = 6
# Sector SSA de STAR en ángulos de barrido (rad), igual que trayectoria.js
X0, Y0, WS = -0.0525042, -0.0362042, 0.2014
HS = WS * 0.6
TAMS = (1800, 3600)
# Clases en mm/h y colores (0 = sin lluvia, transparente)
CORTES = [0.5, 1, 2, 5, 10, 20, 40, 70]
PALETA = [0, 0, 0,  150, 210, 255,  70, 140, 255,  30, 60, 210,  40, 190, 60,
          255, 230, 0,  255, 140, 0,  225, 25, 25,  230, 0, 230]


def bajar(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:
            if i == tries - 1:
                raise
            print('reintento', url, e)


def listar(ahora):
    archivos = {}
    for h in range(HORAS + 1):
        t = ahora - timedelta(hours=h)
        pref = f'{PREF}/{t:%Y/%m/%d/%H}/'
        xml = bajar(f'{BUCKET}/?list-type=2&prefix={pref}').decode()
        for k in re.findall(r'<Key>([^<]+\.nc)</Key>', xml):
            m = re.search(r'_s(\d{4})(\d{2})(\d{2})(\d{2})(\d{2})', k)
            if not m:
                continue
            t0 = datetime(*map(int, m.groups()), tzinfo=timezone.utc)
            t0 = t0.replace(minute=t0.minute // 10 * 10)
            if ahora - t0 <= timedelta(hours=HORAS, minutes=10):
                archivos[t0] = k   # si hay dos versiones del mismo barrido queda la última listada
    return archivos


def sello(t):
    return f'{t:%Y}{t.timetuple().tm_yday:03d}{t:%H%M}'


def convertir(nc, carpeta, s):
    d = netCDF4.Dataset('mem', memory=nc)
    d.set_auto_maskandscale(False)
    xv, yv = d['x'], d['y']
    nx, ny = len(d.dimensions['x']), len(d.dimensions['y'])
    for Wo in TAMS:
        Ho = int(Wo * 0.6)
        xs = X0 + (np.arange(Wo) + .5) * WS / Wo
        ys = Y0 - (np.arange(Ho) + .5) * HS / Ho
        ix = np.rint((xs - xv.add_offset) / xv.scale_factor).astype(int)
        iy = np.rint((ys - yv.add_offset) / yv.scale_factor).astype(int)
        okx, oky = (ix >= 0) & (ix < nx), (iy >= 0) & (iy < ny)
        r0, r1 = iy[oky].min(), iy[oky].max() + 1
        c0, c1 = ix[okx].min(), ix[okx].max() + 1
        crudo = d['RRQPE'][r0:r1, c0:c1]
        q = d['DQF'][r0:r1, c0:c1]
        mm = crudo.astype(np.float32) * float(d['RRQPE'].scale_factor)
        mm[(crudo < 0) | ((q & 3) != 0)] = 0   # sin dato, mala estimación o zona sin cobertura
        sub = mm[np.clip(iy - r0, 0, r1 - r0 - 1)][:, np.clip(ix - c0, 0, c1 - c0 - 1)]
        sub[~oky, :] = 0
        sub[:, ~okx] = 0
        im = Image.fromarray(np.digitize(sub, CORTES).astype(np.uint8), 'P')
        im.putpalette(PALETA + [0] * (768 - len(PALETA)))
        im.save(os.path.join(carpeta, f'{s}_{Wo}.png'), optimize=True, transparency=0)
    d.close()


def main():
    carpeta = sys.argv[1]
    os.makedirs(carpeta, exist_ok=True)
    ahora = datetime.now(timezone.utc)
    archivos = listar(ahora)
    quiero = {sello(t): k for t, k in archivos.items()}
    hechos = {f.split('_')[0] for f in os.listdir(carpeta) if f.endswith('_3600.png')}
    nuevos = 0
    for s in sorted(quiero):
        if s in hechos:
            continue
        try:
            convertir(bajar(f'{BUCKET}/{quiero[s]}'), carpeta, s)
            nuevos += 1
            print('nuevo', s)
        except Exception as e:
            print('falló', s, e)
    listos = sorted(f.split('_')[0] for f in os.listdir(carpeta) if f.endswith('_3600.png'))
    viejos = [s for s in listos if s not in quiero]
    for s in viejos:
        for w in TAMS:
            try:
                os.remove(os.path.join(carpeta, f'{s}_{w}.png'))
            except FileNotFoundError:
                pass
    listos = [s for s in listos if s in quiero]
    with open(os.path.join(carpeta, 'index.json'), 'w') as f:
        json.dump({'cuadros': listos, 'actualizado': ahora.strftime('%Y-%m-%dT%H:%MZ'),
                   'cortes_mm_h': CORTES, 'fuente': 'NOAA/NESDIS Enterprise Rain Rate (GOES-19 RRQPE)'}, f)
    cambio = bool(nuevos or viejos)
    print(f'{nuevos} nuevos, {len(viejos)} borrados, {len(listos)} en total')
    if os.environ.get('GITHUB_OUTPUT'):
        with open(os.environ['GITHUB_OUTPUT'], 'a') as f:
            f.write(f'cambio={"si" if cambio else "no"}\n')


if __name__ == '__main__':
    main()
