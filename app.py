"""
Tool4BrC – interfaz web interactiva (Flask).

Permite:
  * Leer una explicación del método (pestaña "Cómo funciona").
  * Explorar los límites del índice de refracción imaginario (k) según las clases de Saleh.
  * Calcular la absorción a 370 nm para unas concentraciones y unos k dados.
  * Lanzar experimentos de optimización en vivo (datos reales si existe ../absorption,
    CSV subidos por el usuario, o un conjunto sintético con k "verdaderos" conocidos).

Ejecutar desde la raíz del repo (las rutas de core_data/ son relativas):
    .venv/bin/python app.py      ->  http://127.0.0.1:5000
"""
import inspect
import io
import os
import time
import uuid

import numpy as np
import pandas as pd
from flask import Flask, jsonify, render_template, request
from scipy.optimize import Bounds

from modules import (brown_carbon_ri_boundaries as brb, constants, data_processing as dp,
                     optimization, ri_constraints_nosecondary, ri_optimization_constraints)

os.chdir(os.path.dirname(os.path.abspath(__file__)))
app = Flask(__name__)
# No escribir num_val/*.csv desde la app (contaminaría num_points_table.py con datos sintéticos)
optimization._save_num_val = lambda *a, **k: None

OBS_PATH = '../absorption/NInventory/obs/absorption/absorption_brc370.csv'
MOD_DIR = '../absorption/NInventory/mod/4brc/2018/BestModObs/'

# Definición de los dos modelos ("cases")
CASES = {
    'secondary': {
        'label': 'POA + SOA por fuente (10 especies)',
        'species': constants.SPECIES,
        'initial': constants.INITIAL_RI_VALUES,
        'slots': ['poa_gfas', 'soa_gfas', 'poa_res', 'soa_res', 'poa_shp', 'soa_shp',
                  'poa_trf', 'soa_trf', 'poa_oth', 'soa_oth'],
        'constraints_module': ri_optimization_constraints,
        'presets': {
            'strongly':   ['s', 'm', 'm', 'w', 'm', 'w', 'vw', 'vw', 'vw', 'vw'],
            'moderately': ['m', 'w', 'm', 'w', 'm', 'w', 'vw', 'vw', 'vw', 'vw'],
            'weakly':     ['w', 'vw', 'w', 'vw', 'w', 'vw', 'vw', 'vw', 'vw', 'vw'],
            'random':     ['vw'] * 10,
        },
    },
    'nosecondary': {
        'label': 'OA total por fuente (5 especies, Caso 4)',
        'species': constants.SPECIESNOSECONDARY,
        'initial': constants.INITIAL_RI_VALUES_NOSECONDARY,
        'slots': ['gfas', 'resi', 'ship', 'traf', 'othr'],
        'constraints_module': ri_constraints_nosecondary,
        'presets': {
            'strongly':   ['s', 'm', 'm', 'vw', 'vw'],
            'moderately': ['m', 'm', 'm', 'vw', 'vw'],
            'weakly':     ['w', 'w', 'w', 'vw', 'vw'],
            'random':     ['vw'] * 5,
            'newcase':    ['m', 'w', 'w', 'w', 'vw'],
        },
    },
}

EXPERIMENTS = {}   # id -> resultado (en memoria, se pierde al reiniciar)
UPLOADS = {}       # id -> (model_df, obs_df)


# ----------------------------------------------------------------- utilidades
def get_bounds(case, classes, wavelength):
    cfg = CASES[case]
    kw = dict(zip(cfg['slots'], classes))
    if case == 'secondary':
        b, tags = brb.get_ri_bounds(wavelength=wavelength, **kw)
    else:
        b, tags = brb.getRiBoundsNoSecondary(wavelength=wavelength, **kw)
    rows = []
    for sp, (key, v), x0 in zip(cfg['species'], b.items(), cfg['initial']):
        lo, hi = float(v['start']), float(v['end'])
        rows.append({'species': sp, 'class': tags[key], 'lo': lo, 'hi': hi,
                     'initial': x0, 'initial_clipped': float(np.clip(x0, lo, hi)),
                     'outside': not (lo <= x0 <= hi)})
    return rows


def absorption(case, station, model, ri):
    if case == 'secondary':
        return dp.calculate_abs_modeled(station, model, list(ri))
    return dp.calculateAbsModeledNoSecondary(station, model, list(ri))


def to_nosecondary(df):
    df = df.copy()
    for new, (p, s) in {'gfas': ('poagfs', 'soagfs'), 'resi': ('poares', 'soares'),
                        'ship': ('poashp', 'soashp'), 'traf': ('poatrf', 'soatrf'),
                        'othr': ('poaoth', 'soaoth')}.items():
        if new not in df.columns and p in df.columns:
            df[new] = df[p] + df[s]
    return df


def stats(obs, mod):
    o, m = obs.align(mod, join='inner')
    ok = o.notna() & m.notna() & (o > 0)
    o, m = o[ok], m[ok]
    if len(o) < 2:
        return {}
    r = m / o
    return {'n': int(len(o)),
            'R': round(float(np.corrcoef(o, m)[0, 1]), 3),
            'MAE': round(float(np.mean(np.abs(m - o))), 3),
            'NMB_%': round(float((m - o).sum() / o.sum() * 100), 1),
            'FB_%': round(float(2 * (m.mean() - o.mean()) / (m.mean() + o.mean()) * 100), 1),
            'FAC2_%': round(float(((r >= 0.5) & (r <= 2)).mean() * 100), 1)}


def synthetic_dataset(case, true_ri, n_days=120, noise=0.15, seed=0):
    """Masas sintéticas con estacionalidad y 'observaciones' generadas con k verdaderos + ruido."""
    rng = np.random.default_rng(seed)
    t = pd.date_range('2018-01-01', periods=n_days, freq='3D')
    doy = t.dayofyear.values
    winter = 1 + 0.8 * np.cos(2 * np.pi * doy / 365)          # más quema residencial en invierno
    summer = 1 + 0.8 * np.cos(2 * np.pi * (doy - 200) / 365)  # incendios en verano
    base = {'poagfs': 0.3 * summer, 'soagfs': 0.4 * summer, 'poares': 0.8 * winter,
            'soares': 0.6 * winter, 'poashp': 0.15, 'soashp': 0.1, 'poatrf': 0.5,
            'soatrf': 0.4, 'poaoth': 0.3, 'soaoth': 0.5}
    mod = pd.DataFrame({k: np.asarray(v * rng.lognormal(0, 0.4, n_days)) for k, v in base.items()})
    mod['time'] = t
    mod['station_name'] = 'SYNTH'
    if case == 'nosecondary':
        mod = to_nosecondary(mod)
    truth = absorption(case, 'SYNTH', mod, true_ri)['AbsBrC370'].values
    obs = pd.DataFrame({'time': t, 'station_name': 'SYNTH',
                        'AbsBrC370': truth * rng.lognormal(0, noise, n_days)})
    return mod, obs


def real_dataset(stations):
    obs = pd.read_csv(OBS_PATH)
    frames = []
    for st in stations:
        df = pd.read_csv(f'{MOD_DIR}best_{st}.csv', index_col=0, parse_dates=True)
        df['time'] = df.index
        df['station_name'] = st
        frames.append(df.reset_index(drop=True))
    return pd.concat(frames, ignore_index=True), obs


def real_stations():
    if not os.path.exists(OBS_PATH):
        return []
    return sorted(pd.read_csv(OBS_PATH, usecols=['station_name'])['station_name'].unique())


# ----------------------------------------------------------------- rutas
@app.route('/')
def index():
    return render_template('index.html')


@app.get('/api/config')
def config():
    return jsonify({
        'cases': {k: {'label': v['label'], 'species': v['species'], 'initial': v['initial'],
                      'presets': v['presets']} for k, v in CASES.items()},
        'classes': {k: {'name': brb.names[k], 'k': v['k'], 'w': v['w']}
                    for k, v in brb.dict_of_params.items()},
        'real_stations': real_stations(),
        'constraints': {k: [{'name': n, 'doc': (inspect.getdoc(f) or '').split('\n')[0]}
                            for n, f in inspect.getmembers(v['constraints_module'], inspect.isfunction)
                            if n.startswith('constraint')]
                        for k, v in CASES.items()},
    })


@app.post('/api/bounds')
def bounds_api():
    d = request.json
    return jsonify(get_bounds(d['case'], d['classes'], float(d.get('wavelength', 370))))


@app.post('/api/calculator')
def calculator():
    d = request.json
    case = d['case']
    species = CASES[case]['species']
    conc = [float(x) for x in d['conc']]
    ri = [float(x) for x in d['ri']]
    model = pd.DataFrame({s: [c] for s, c in zip(species, conc)})
    model['time'] = ['2018-01-01']
    model['station_name'] = 'CALC'
    per_species = []
    for i, s in enumerate(species):       # contribución de cada especie
        m = model.copy()
        for j, s2 in enumerate(species):
            if j != i:
                m[s2] = 0.0
        a = float(absorption(case, 'CALC', m, ri)['AbsBrC370'].iloc[0])
        per_species.append({'species': s, 'conc': conc[i], 'ri': ri[i], 'abs': a,
                            'mac': a / conc[i] if conc[i] > 0 else None})
    return jsonify({'total': sum(p['abs'] for p in per_species), 'per_species': per_species})


@app.post('/api/upload')
def upload():
    try:
        mod = pd.read_csv(io.BytesIO(request.files['model'].read()))
        obs = pd.read_csv(io.BytesIO(request.files['obs'].read()))
    except Exception as e:
        return jsonify({'error': f'No se pudieron leer los CSV: {e}'}), 400
    for df, need in ((mod, ['time']), (obs, ['time', 'AbsBrC370'])):
        miss = [c for c in need if c not in df.columns]
        if miss:
            return jsonify({'error': f'Faltan columnas {miss}'}), 400
    for df in (mod, obs):
        if 'station_name' not in df.columns:
            df['station_name'] = 'UPLOAD'
    uid = uuid.uuid4().hex[:8]
    UPLOADS[uid] = (mod, obs)
    return jsonify({'upload_id': uid, 'stations': sorted(mod['station_name'].unique().tolist()),
                    'columns': mod.columns.tolist(), 'n_model': len(mod), 'n_obs': len(obs)})


@app.post('/api/run')
def run():
    d = request.json
    case = d['case']
    cfg = CASES[case]
    # La absorción se calcula a constants.WAVELENGTH (370 nm): los límites deben ser coherentes.
    rows = get_bounds(case, d['classes'], constants.WAVELENGTH)
    lb = [r['lo'] for r in rows]
    ub = [r['hi'] for r in rows]
    if any(l > u for l, u in zip(lb, ub)):
        return jsonify({'error': 'Algún límite inferior es mayor que el superior'}), 400
    bounds = Bounds(lb, ub)
    initial = [float(x) for x in d.get('initial') or cfg['initial']]
    active = set(d.get('constraints', []))
    cons = [{'type': 'ineq', 'fun': f}
            for n, f in inspect.getmembers(cfg['constraints_module'], inspect.isfunction)
            if n in active]

    source = d.get('source', 'synthetic')
    truth = None
    try:
        if source == 'synthetic':
            truth = [float(x) for x in d['true_ri']]
            mod, obs = synthetic_dataset(case, truth, n_days=int(d.get('n_days', 120)),
                                         noise=float(d.get('noise', 0.15)), seed=int(d.get('seed', 0)))
        elif source == 'real':
            stations = d.get('stations') or []
            if not stations:
                return jsonify({'error': 'Elige al menos una estación'}), 400
            mod, obs = real_dataset(stations)
        else:
            mod, obs = UPLOADS[d['upload_id']]
            mod, obs = mod.copy(), obs.copy()
        if case == 'nosecondary':
            mod = to_nosecondary(mod)
        missing = [s for s in cfg['species'] if s not in mod.columns]
        if missing:
            return jsonify({'error': f'El CSV del modelo no tiene las columnas {missing}'}), 400
        mod['time'] = pd.to_datetime(mod['time'])
        obs['time'] = pd.to_datetime(obs['time'])
        obs = obs[obs['AbsBrC370'] > 0]
        stations = sorted(set(mod['station_name']) & set(obs['station_name']))
        if not stations:
            return jsonify({'error': 'No hay estaciones comunes entre modelo y observaciones'}), 400

        t0 = time.time()
        opt = optimization.optimizeStationsNoSecondary if case == 'nosecondary' else optimization.optimize_stations
        res = opt(stations, mod, obs, d.get('method', 'SLSQP'), bounds, cons, initial, by_season='no')
        elapsed = time.time() - t0
    except KeyError as e:
        return jsonify({'error': f'Dato no encontrado: {e}'}), 400
    except FileNotFoundError as e:
        return jsonify({'error': f'Archivo no encontrado: {e}'}), 400

    x0 = np.clip(initial, lb, ub)
    series, st_table = {}, []
    for st in stations:
        o = obs[obs['station_name'] == st].set_index('time')['AbsBrC370'].groupby(level=0).mean()
        a0 = absorption(case, st, mod, x0)['AbsBrC370']
        a1 = absorption(case, st, mod, res.x)['AbsBrC370']
        a0.index = pd.to_datetime(a0.index)
        a1.index = pd.to_datetime(a1.index)
        series[st] = {'obs_t': o.index.strftime('%Y-%m-%d').tolist(), 'obs': o.round(4).tolist(),
                      'mod_t': a1.index.strftime('%Y-%m-%d').tolist(),
                      'initial': a0.round(4).tolist(), 'optimized': a1.round(4).tolist()}
        st_table.append({'station': st, 'initial': stats(o, a0), 'optimized': stats(o, a1)})

    eid = uuid.uuid4().hex[:8]
    exp = {
        'id': eid, 'name': d.get('name') or f'Exp {len(EXPERIMENTS) + 1}', 'case': case,
        'source': source, 'classes': d['classes'], 'constraints': sorted(active),
        'success': bool(res.success), 'message': str(res.message), 'nit': int(getattr(res, 'nit', 0)),
        'cost': float(res.fun), 'elapsed_s': round(elapsed, 2),
        'ri': [{'species': s, 'initial': float(i), 'optimized': float(v), 'lo': l, 'hi': h,
                'truth': (truth[k] if truth else None),
                'at_bound': bool(np.isclose(v, l, rtol=1e-3) or np.isclose(v, h, rtol=1e-3))}
               for k, (s, i, v, l, h) in enumerate(zip(cfg['species'], x0, res.x, lb, ub))],
        'stats': st_table, 'series': series,
    }
    EXPERIMENTS[eid] = exp
    return jsonify(exp)


@app.get('/api/experiments')
def experiments():
    return jsonify([{k: e[k] for k in ('id', 'name', 'case', 'source', 'cost', 'success', 'ri', 'stats')}
                    for e in EXPERIMENTS.values()])


@app.delete('/api/experiments/<eid>')
def delete_experiment(eid):
    EXPERIMENTS.pop(eid, None)
    return jsonify({'ok': True})


if __name__ == '__main__':
    app.run(debug=True, port=int(os.environ.get('PORT', 5000)))
