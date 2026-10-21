"""Article counterparts and native-mesh diagnostics for the adaptive TEAM36 run."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
from skfem import Basis

from .team36_adaptive import CurieMeshControls
from .team36_model import Team36Parameters, BilletPatch, build_team36, MU0
from .team36_run import _fingerprint, _write_json


def load_saved_state(directory, step):
    """Restore saved coordinates/DOF ordering; never solve or transfer fields."""
    from .team36_front import label_regions
    directory = Path(directory)
    metadata = json.loads((directory/'metadata.json').read_text(encoding='utf-8'))
    p = Team36Parameters(**metadata['parameters'])
    with np.load(directory/f'state_{step:04d}.npz', allow_pickle=False) as z:
        patches = tuple(BilletPatch(**{**v, 'bounds': tuple(v['bounds'])})
                        for v in json.loads(str(z['layout'])))
        setup = build_team36(p, output_directory=directory/f'post_mesh_{step:04d}', billet_patches=patches)
        if not np.array_equal(setup.em.skmesh.t, z['em_t']) or not np.array_equal(setup.heat.skmesh.t, z['heat_t']):
            raise ValueError('Saved connectivity differs from rebuilt native DOF ordering.')
        setup.em.skmesh = replace(setup.em.skmesh, doflocs=z['em_p'].copy())
        setup.heat.skmesh = replace(setup.heat.skmesh, doflocs=z['heat_p'].copy())
        t, a = z['temperature'].copy(), z['field'].copy()
        label_regions(setup, t, CurieMeshControls(**metadata['controls']),field=a)
        if _fingerprint(setup) != str(z['mesh_sha256']):
            raise ValueError('Saved state mesh fingerprint mismatch.')
        setup.mesh_report = json.loads(str(z['mesh_report']))
    temperatures = np.full(setup.em.skmesh.nelements, p.initial_temperature_c+273.15)
    temperatures[setup.em_cells] = setup.heat.compute_T_elem(t)
    setup.em.fields['T'] = temperatures
    for name in setup.billet_names:
        setup.em.materials[name].Sigma = setup.conductivity(temperatures[setup.em.skmesh.subdomains[name]])
    return setup, t, a


def create_validation_plots(directory, *, result=None):
    """PNG/PDF figures, exact saved-time profiles, and explicit energy accounting."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.patches import Rectangle
    from ..post.fields import MagneticFieldEvaluator
    from ..post.scalar import volume_weights
    from ..post.losses import JouleLossEvaluator
    from .team36_adaptive_study import radial_diagnostics
    from .team36_front import billet_coefficients
    from .team36_model import Team36PaperModelA, Team36PaperModelB, paper_cp_primitive
    from .team36_paper_data import CP_T_C, CP_VALUES, K_T_C, K_VALUES, SIGMA_T_C, SIGMA_VALUES
    from .team36 import TEAM36_H_TABLE, TEAM36_MU20_TABLE
    from .team36_validation import PAPER_PROFILE_TIMES

    directory = Path(directory)
    ledger = json.loads((directory/'ledger.json').read_text(encoding='utf-8'))
    metadata = json.loads((directory/'metadata.json').read_text(encoding='utf-8'))
    rows, events = ledger['rows'], ledger['events']
    p = Team36Parameters(**metadata['parameters'])
    times = np.array([row['time_s'] for row in rows])
    output = directory/'plots'
    output.mkdir(exist_ok=True)
    files = []
    def save(fig, name):
        fig.tight_layout()
        for extension in ('png', 'pdf'):
            path = output/f'{name}.{extension}'
            fig.savefig(path, dpi=170)
            files.append(str(path))
        plt.close(fig)
    def mesh_lines(ax, mesh, *, linewidth=.25):
        segments = mesh.p[:, mesh.facets].transpose(2, 1, 0)*1000
        ax.add_collection(LineCollection(segments, colors='#444444', linewidths=linewidth))
    def cell_plot(ax, mesh, values, title, unit):
        poly = mesh.p[:, mesh.t].transpose(2, 1, 0)*1000
        collection = PolyCollection(poly, array=np.asarray(values), cmap='viridis', edgecolors='none', rasterized=True)
        ax.add_collection(collection)
        ax.set(xlim=(0, p.radius_m*1000), ylim=(0, p.half_length_m*1000),
               xlabel='r [mm]', ylabel='z [mm]', title=title)
        ax.figure.colorbar(collection, ax=ax, label=unit)

    # Figures 1--4: declared inputs; Model B is an illustration, not another run.
    fig, ax = plt.subplots(figsize=(5, 7))
    ax.add_patch(Rectangle((0, -500), 30, 1000, facecolor='lightgray', edgecolor='black'))
    for i in range(p.half_turns):
        z0 = p.turn_gap_m/2+i*(p.turn_axial_length_m+p.turn_gap_m)
        for sign in (-1, 1):
            bottom = z0 if sign > 0 else -z0-p.turn_axial_length_m
            ax.add_patch(Rectangle((1000*p.coil_inner_radius_m, 1000*bottom),
                1000*p.turn_radial_width_m, 1000*p.turn_axial_length_m, facecolor='#bb7744', edgecolor='black'))
            ax.add_patch(Rectangle((1000*(p.coil_inner_radius_m+p.turn_wall_m), 1000*(bottom+p.turn_wall_m)),
                1000*(p.turn_radial_width_m-2*p.turn_wall_m), 1000*(p.turn_axial_length_m-2*p.turn_wall_m), facecolor='white'))
    ax.set(xlim=(-2, 80), ylim=(-520, 520), xlabel='r [mm]', ylabel='z [mm]', title='Fig. 1: full mirrored geometry')
    save(fig, 'fig01_geometry')
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, x, y, label in zip(axes.ravel()[:3], (CP_T_C, K_T_C, SIGMA_T_C),
                             (CP_VALUES, K_VALUES, SIGMA_VALUES/1e6), ('cp [J/(kg K)]', 'k [W/(m K)]', 'sigma [MS/m]')):
        ax.plot(x, y, '.-'); ax.set(xlabel='T [C]', ylabel=label); ax.grid(alpha=.25)
    h = np.linspace(0, 600000, 501)
    model = Team36PaperModelA(C=p.model_c)
    axes[1, 1].plot(h, model.forward_b(h, 293.15), label='Model A, C=20, 20 C')
    axes[1, 1].plot(TEAM36_H_TABLE, MU0*TEAM36_H_TABLE*TEAM36_MU20_TABLE, '.', label='Literal Table 2')
    axes[1, 1].set(xlabel='H [A/m]', ylabel='B [T]'); axes[1, 1].legend()
    fig.suptitle('Fig. 2: paper transport digitization and magnetic input')
    save(fig, 'fig02_materials')
    hh, tt = np.meshgrid(np.linspace(0, 8000, 90), np.linspace(20, 850, 100))
    for name, choices, factory in (
        ('fig03_model_a', (20., 100.), lambda v: Team36PaperModelA(C=v, temperature_unit='C')),
        ('fig04_model_b_illustration', (6., 16.), lambda v: Team36PaperModelB(alpha=v, temperature_unit='C'))):
        fig = plt.figure(figsize=(12, 5))
        for column, value in enumerate(choices):
            ax = fig.add_subplot(1, 2, column+1, projection='3d')
            temperature = tt if 'model_a' in name else np.minimum(tt, p.curie_c)
            ax.plot_surface(hh, temperature, factory(value).relative_permeability(hh, temperature), cmap='viridis', rasterized=True)
            ax.set(xlabel='H [A/m]', ylabel='T [C]', zlabel='mu_r', title=f'parameter={value:g}')
        fig.suptitle('Constitutive illustrations; coupled run uses only Model A, C=20')
        save(fig, name)

    power = np.array([v['power_w'] for v in rows])
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    axes[0].plot(times, power/1000, '.-', ms=3, label=f'A, C=20; adaptive_1; {p.em_method}')
    axes[0].set(ylabel='Full billet induced power [kW]')
    for key, label in (('center_c', 'axis, z=0'), ('surface_c', 'surface, z=0')):
        axes[1].plot(times, [v[key] for v in rows], label=label)
    axes[1].axhline(p.curie_c, color='gray', ls=':', label='Curie'); axes[1].set(ylabel='T [C]')
    for ax in axes: ax.set(xlabel='t [s]', xlim=(0, times[-1])); ax.legend(); ax.grid(alpha=.25)
    fig.suptitle('Fig. 6: fresh article-data coupled history; actual accepted time steps')
    save(fig, 'fig06_power_temperature')

    observations = sorted(set((0., min(1., float(times[-1])), float(times[-1]),
                                *[v for v in PAPER_PROFILE_TIMES if v <= times[-1]])))
    profiles, snapshot_metrics, final_state = {}, {}, None
    for target in observations:
        matches = np.flatnonzero(np.isclose(times, target, rtol=0, atol=1e-12))
        if not len(matches):
            continue
        k = int(matches[0])
        if result is not None and k == len(rows)-1:
            setup, t, a = result.setup, result.temperature, result.field
        else:
            setup, t, a = load_saved_state(directory, k)
        report, profile = radial_diagnostics(setup, t, a)
        profiles[target] = profile
        snapshot_metrics[str(target)] = dict(ripple=report, mesh=setup.mesh_report)
        if k == len(rows)-1: final_state = (setup, t, a)
        np.savetxt(directory/f'validation_profile_{target:05.1f}s.csv', np.column_stack(list(profile.values())),
                   delimiter=',', header=','.join(profile), comments='')
        label = f'{target:05.1f}s'
        print(f'Plotting exact saved state t={target:g} s', flush=True)
        fig, axes = plt.subplots(1, 3, figsize=(13, 7))
        for ax in axes: mesh_lines(ax, setup.em.skmesh)
        axes[0].set(xlim=(0, 180), ylim=(0, 650), title='Full EM mesh')
        axes[1].set(xlim=(0, 30), ylim=(0, 500), title='Actual mapped billet mesh')
        axes[2].set(xlim=(0, 30), ylim=(0, 20), title='Midplane radial detail')
        for ax in axes: ax.set(xlabel='r [mm]', ylabel='z [mm]')
        fig.suptitle(f'Figs. 5/8: actual saved mesh at {target:g} s')
        save(fig, f'fig05_08_mesh_{label}')
        em_basis, heat_basis = Basis(setup.em.skmesh, setup.em.elemtype), Basis(setup.heat.skmesh, setup.heat.elemtype)
        temperature = setup.heat.compute_T_elem(t)
        b = setup.em.compute_Bmag_elem(a)[setup.em_cells]
        law = setup.em.materials[setup.billet_names[0]].constitutive_model
        mu = 1/(MU0*law.reluctivity(n_elements=len(b), Bmag=b, T=temperature))
        sigma = setup.conductivity(temperature)
        # A and its derivatives are evaluated natively; cell color is explicitly P0.
        heat_a = billet_coefficients(setup, a)
        aq = np.asarray(heat_basis.interpolate(heat_a))
        aq2 = np.sum(heat_basis.dx*abs(aq)**2, axis=1)/np.sum(heat_basis.dx, axis=1)
        joule = JouleLossEvaluator(setup.em, materials=setup.billet_names).evaluate(a, convention='rms')
        q = np.zeros(setup.em.skmesh.nelements)
        for name, sample in joule.samples.items():
            q[setup.em.skmesh.subdomains[name]] = np.sum(sample.weights*sample.power_density, axis=1)/np.sum(sample.weights, axis=1)
        fig, axes = plt.subplots(2, 3, figsize=(14, 11))
        for ax, values, title, unit in zip(axes.ravel(),
                (temperature-273.15, b, mu, q[setup.em_cells]/1e6, sigma/1e6, np.sqrt(aq2)),
                ('Cell-mean temperature', 'Assembly |B| RMS', 'Assembly mu_r', 'Cell-average Joule loss', 'Conductivity', 'Cell RMS |A_phi|'),
                ('C', 'T', '1', 'MW/m^3', 'MS/m', 'Wb/m')):
            cell_plot(ax, setup.heat.skmesh, values, title, unit)
        fig.suptitle(f'Native Q2 fields at {target:g} s; no spatial smoothing')
        save(fig, f'fields_{label}')
        fig, axes = plt.subplots(2, 2, figsize=(12, 8))
        for ax, key, unit in zip(axes.ravel(), ('temperature_c', 'mu_r', 'b_rms_t', 'mu_assembled'), ('T [C]', 'pointwise mu_r', '|B| RMS [T]', 'P0 assembly mu_r')):
            ax.plot(profile['radius_m']*1000, profile[key]); ax.set(xlabel='r [mm]', ylabel=unit); ax.grid(alpha=.25)
        fig.suptitle(f'Exact midplane profiles, t={target:g} s')
        save(fig, f'profiles_{label}')
        # Export the actual moved mesh, not the Gmsh logical seed.
        import meshio
        tags = np.zeros(setup.em.skmesh.nelements, dtype=int)
        field_data = {}
        for tag, (name, cells) in enumerate(setup.em.skmesh.subdomains.items(), 1):
            tags[cells] = tag; field_data[name] = np.array([tag, 2])
        meshio.write(output/f'actual_em_{label}.msh', meshio.Mesh(
            np.vstack([setup.em.skmesh.p, np.zeros(setup.em.skmesh.nvertices)]).T,
            [('quad', setup.em.skmesh.t.T)], field_data=field_data,
            cell_data={'gmsh:physical': [tags], 'gmsh:geometrical': [tags]}), file_format='gmsh22', binary=True)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    if 62.5 in profiles:
        v = profiles[62.5]
        for ax, key, ylabel in zip(axes, ('mu_r', 'temperature_c'), ('mu_r', 'T [C]')):
            ax.plot(v['radius_m']*1000, v[key]); ax.set(xlabel='r [mm]', ylabel=ylabel); ax.grid(alpha=.25)
        axes[1].axhline(p.curie_c, color='gray', ls=':')
        fig.suptitle('Fig. 7: exactly 62.5 s, unsmoothed saved solution')
        save(fig, 'fig07_profiles_62_5s')
    else:
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(9, 5))
    for target in PAPER_PROFILE_TIMES:
        if target in profiles:
            v = profiles[target]; ax.plot(v['radius_m']*1000, v['mu_r'], label=f'{target:g} s')
    ax.set(xlabel='r [mm]', ylabel='mu_r', title='Fig. 9: moving Curie front, exact article times'); ax.grid(alpha=.25)
    if ax.lines: ax.legend()
    save(fig, 'fig09_permeability_history')

    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    axes[0, 0].plot(times, [v['energy_j']/1e6 for v in rows]); axes[0, 0].set(ylabel='Induced energy [MJ]')
    for key in ('em_residual', 'heat_residual', 'balance_relative', 'transfer_relative', 'interface_jump_l2'):
        axes[0, 1].semilogy(times, np.maximum([v[key] for v in rows], 1e-18), label=key)
    axes[0, 1].legend(fontsize=8); axes[0, 1].set(ylabel='Algebraic error / jump norm')
    for key in ('em_dofs', 'thermal_dofs'):
        axes[1, 0].step(times, [v[key] for v in rows], where='post', label=key)
    axes[1, 0].legend(); axes[1, 0].set(ylabel='DOFs')
    axes[1, 1].plot(times, [v['em_iterations'] for v in rows], label='EM iterations')
    axes[1, 1].plot(times, [v['em_seconds'] for v in rows], label='EM seconds'); axes[1, 1].legend()
    for ax in axes.ravel(): ax.set(xlabel='t [s]'); ax.grid(alpha=.25)
    save(fig, 'energy_convergence_cost')
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    if events:
        et = [v['time_s'] for v in events]
        for key in ('energy_relative', 'quadrature_relative'):
            axes[0].semilogy(et, [max(v['transfer'][key], 1e-18) for v in events], '.-', label=key)
        axes[0].legend(); axes[0].set(ylabel='Remap relative error')
        axes[1].plot(et, [v['transfer']['max_nodal_correction_k'] for v in events], '.-')
    axes[1].set(ylabel='Max nodal remap correction [K]')
    for ax in axes: ax.set(xlabel='t [s]'); ax.grid(alpha=.25)
    save(fig, 'remap_conservation')

    setup, t, a = final_state
    basis = Basis(setup.heat.skmesh, setup.heat.elemtype, intorder=8)
    weights = volume_weights(basis, 'axi')
    final = np.asarray(basis.interpolate(t))-273.15
    enthalpy = 2*p.density_kg_m3*float(np.sum(weights*(paper_cp_primitive(final)-paper_cp_primitive(p.initial_temperature_c))))
    dt = np.diff(times)
    energy = float(rows[-1]['energy_j'])
    boundary = float(np.dot(dt, [v['boundary_loss_w'] for v in rows[1:]]))
    storage = float(np.dot(dt, [v['storage_w'] for v in rows[1:]]))
    peak = int(np.argmax(power))
    metrics = dict(end_time_s=float(times[-1]), states=len(rows), completed=bool((directory/'run_summary.json').exists()),
        initial_state=metadata['initial_state'], material_model=p.material_model, property_source=p.property_source,
        em_method=p.em_method, heat_method=p.heat_method,
        mass_kg=2*p.density_kg_m3*float(np.sum(weights)), induced_energy_j=energy,
        boundary_energy_j=boundary, discrete_storage_j=storage, physical_enthalpy_rise_j=enthalpy,
        discrete_balance_relative=(energy-boundary-storage)/max(energy, 1.),
        enthalpy_balance_relative=(energy-boundary-enthalpy)/max(energy, 1.),
        peak_power_w=float(power[peak]), peak_time_s=float(times[peak]), remeshes=len(events),
        final_center_c=rows[-1]['center_c'], final_surface_c=rows[-1]['surface_c'],
        max_em_residual=max(v['em_residual'] for v in rows), max_heat_residual=max(v['heat_residual'] for v in rows),
        max_source_transfer_relative=max(v['transfer_relative'] for v in rows),
        max_heat_balance_relative=max(v['balance_relative'] for v in rows),
        max_interface_jump_l2=max(v['interface_jump_l2'] for v in rows),
        article_energy_j=2.48e7, article_energy_interval='Not explicitly specified by Table 3; Fig. 6 shows 0..80 s.',
        article_curve_uncertainty='Raster only; no exact numerical reference curve.',
        snapshots=snapshot_metrics)
    _write_json(directory/'validation_assessment.json', metrics)
    _write_json(output/'validation_manifest.json', files)
    return metrics
