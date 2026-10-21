"""Energy/accounting assessment of saved TEAM36 states, without changing solves."""

import numpy as np
from skfem import Basis

from ..post.scalar import volume_weights
from .team36 import TEAM36_CP_T_C,TEAM36_CP_J_KGK
from .team36_run import _write_json


def heat_capacity_primitive(temperature_c):
    """Integral of the unchanged piecewise-linear cp table [J/kg].

    Constant endpoint extension agrees with the existing material interpolation.
    The arbitrary primitive origin is zero Celsius; differences are physical.
    """
    x,y=TEAM36_CP_T_C,TEAM36_CP_J_KGK
    cumulative=np.r_[0.,np.cumsum(.5*(y[:-1]+y[1:])*np.diff(x))]
    t=np.asarray(temperature_c,dtype=float)
    index=np.clip(np.searchsorted(x,t,side='right')-1,0,len(x)-2)
    delta=t-x[index]
    value=cumulative[index]+y[index]*delta+.5*(y[index+1]-y[index])/(x[index+1]-x[index])*delta**2
    return np.where(t<x[0],y[0]*(t-x[0]),np.where(t>x[-1],cumulative[-1]+y[-1]*(t-x[-1]),value))


def assess_run(result):
    setup,p=result.setup,result.setup.params
    rows=result.diagnostics
    times=np.array([float(row['time_s']) for row in rows])
    power=np.array([float(row['power_w']) for row in rows])
    energy=float(rows[-1]['energy_j'])
    dt=np.diff(times)
    loss=float(np.dot(dt,[float(row['boundary_loss_w']) for row in rows[1:]]))
    storage=float(np.dot(dt,[float(row['storage_w']) for row in rows[1:]]))
    basis=Basis(setup.heat.skmesh,setup.heat.elemtype,intorder=8)
    weights=volume_weights(basis,'axi')
    final=np.asarray(basis.interpolate(result.T_hist[-1]))-273.15
    primitive=setup.cp_primitive or heat_capacity_primitive
    enthalpy=2*p.density_kg_m3*float(np.sum(weights*(primitive(final)
                -primitive(p.initial_temperature_c))))
    mass=2*p.density_kg_m3*float(np.sum(weights))
    peak=int(np.argmax(power))
    metrics=dict(end_time_s=float(times[-1]),states=len(times),mass_kg=mass,
        material_model=p.material_model,property_source=p.property_source,mesh_cell_type=p.mesh_cell_type,
        energy_induced_j=energy,energy_boundary_out_j=loss,energy_discrete_storage_j=storage,
        physical_enthalpy_rise_j=enthalpy,
        discrete_energy_defect_relative=(energy-loss-storage)/max(energy,1.),
        enthalpy_defect_relative=(energy-loss-enthalpy)/max(energy,1.),
        peak_power_w=float(power[peak]),peak_power_time_s=float(times[peak]),
        final_center_c=float(rows[-1]['center_c']),final_surface_c=float(rows[-1]['surface_c']),
        final_global_max_c=float(rows[-1]['max_c']),
        max_em_residual=max(float(row['em_residual']) for row in rows),
        max_heat_residual=max(float(row['heat_residual']) for row in rows),
        max_transfer_relative=max(float(row['transfer_relative']) for row in rows),
        max_step_balance_relative=max(float(row['balance_relative']) for row in rows),
        max_interface_jump_l2=max(float(row['interface_jump_l2']) for row in rows),profiles={})
    for target in (12.5,25.,49.5,62.5,70.):
        if not np.any(np.isclose(times,target,rtol=0,atol=1e-10)):
            continue
        profile=np.genfromtxt(result.output_directory/f'profile_{target:05.1f}s.csv',delimiter=',',names=True)
        r,t=profile['radius_m'],profile['temperature_c']
        crossing=np.flatnonzero(np.diff(t>=p.curie_c))
        fronts=[float(1000*(r[i]+(p.curie_c-t[i])/(t[i+1]-t[i])*(r[i+1]-r[i]))) for i in crossing]
        metrics['profiles'][str(target)]=dict(center_c=float(t[0]),surface_c=float(t[-1]),
            curie_crossings_mm=fronts,mu_r_center=float(profile['mu_r'][0]),mu_r_surface=float(profile['mu_r'][-1]))
    _write_json(result.output_directory/'assessment.json',metrics)
    label=(f'Model B, alpha={p.model_alpha:g}' if p.material_model=='paper-b'
           else f'Model A, C={p.model_c:g} °C')
    text=f'''# TEAM36 futásértékelés

Végidő: **{times[-1]:g} s**, mentett állapotok: {len(times)}.
{label}; {p.material_model}, tulajdonságok: {p.property_source}.
{p.current_rms_a:g} A RMS/menet, {p.frequency_hz:g} Hz; rögzített {p.mesh_cell_type} háló, rend: {p.order}.
Minden teljesítmény és energia a teljes, tükrözött rúdra vonatkozik.
Az alábbi raszteres összevetés C=20 Model A referenciát idéz; eltérő kiválasztott
modellnél ezek nem azonos modellhez tartozó számszerű hibák. A `paper` transzport
a 2. ábra közelítő digitalizálása, explicit 0–1200 °C tartománnyal.

| Mennyiség | Számított érték |
|---|---:|
| Rúd tömege | {mass:.8g} kg |
| Indukált energia a tényleges laggelt hőforrásból | {energy/1e6:.8g} MJ |
| Nettó kifelé átadott határfelületi hő | {loss/1e6:.8g} MJ |
| Diszkrét BE hőtárolás | {storage/1e6:.8g} MJ |
| Fizikai entalpianövekedés a cp-tábla integráljából | {enthalpy/1e6:.8g} MJ |
| Diszkrét integrált energiamérleg relatív eltérése | {metrics['discrete_energy_defect_relative']:.5e} |
| Fizikai entalpiamérleg relatív eltérése | {metrics['enthalpy_defect_relative']:.5e} |
| Csúcsteljesítmény | {power[peak]/1000:.7g} kW, t={times[peak]:g} s |
| Végső középsíkbeli tengelyhőmérséklet | {metrics['final_center_c']:.7g} °C |
| Végső középsíkbeli felületi hőmérséklet | {metrics['final_surface_c']:.7g} °C |
| Végső teljes tartománybeli maximum | {metrics['final_global_max_c']:.7g} °C |
| Maximális EM-reziduum | {metrics['max_em_residual']:.5e} |
| Maximális termikus reziduum | {metrics['max_heat_residual']:.5e} |
| Maximális hőforrás-átadási relatív hiba | {metrics['max_transfer_relative']:.5e} |

## Értelmezés

A reziduum soronként skálázott algebrai visszafelé hiba; a háló és az időlépés
fizikai pontosságát külön finomítási vizsgálat jellemzi. A diszkrét hőtárolás
a ténylegesen elfogadott tömegmátrixokból származik. A cp(T) elemenkénti,
végponti backward Euler kezelése miatt ez eltérhet a térbeli hőmérsékletmezőből
integrált fizikai entalpiától. Az eltérést mértem, az anyagtáblákat nem módosítottam.

A referencia Model A, C=20 °C indukált energiája **2,48·10⁷ J**. Az ehhez
tartozó integrálási időtartam a rendelkezésre álló leírásban nem egyértelmű;
ezért a mostani végidő energiájához nem rendelek mesterséges relatív referenciahibát.
A 700 °C-os eredeti ellenállásadat 9,50·10⁻⁶ Ωm változatlan maradt.
A referencia raszteres görbéi közelítő összehasonlításra alkalmasak; digitális
görbeadatot nem helyettesítettem feltételezett pontos számokkal.

## Összevetés a referencia ábráival

A referencia 6(a) ábráján a C=20 °C modell csúcsa szemrevételezéssel körülbelül
350 kW, a 15–20 s közötti tartományban. A jelen futás mért csúcsa
{power[peak]/1000:.7g} kW, t={times[peak]:g} s-nál. Ez raszteres ábráról
becsült összevetés, nem pontos referencia-adatsorhoz számított hibamérték.
A csúcsot követő teljesítménycsökkenés tendenciája közös; önmagában ez nem
igazolja a teljesítményszintek vagy a hőmérsékletprofilok egyezését.

A forráscikk nem ad ellenállás-táblázatot: a kiugró 700 °C-os érték a megőrzött
régi bemeneti táblából származik. A vezetőképesség e miatti bemélyedése lehet
az eltérés egyik oka, de ebből az egyetlen, változatlan adatokkal futtatott
modellből nem bizonyítható az ok-okozati kapcsolat. Eltérő anyagadatú kontrollfutás
nem készült. A régi mágneses anyagmodell interpolációs és kis térerősségű
szabályait is megőriztük; a többféle referenciamodell különbségei is számítanak.

## Középsíkbeli profilok

| Idő [s] | Tengely [°C] | Felület [°C] | T=770 °C metszések sugara [mm] |
|---:|---:|---:|---|
'''
    for time,profile in metrics['profiles'].items():
        fronts=', '.join(f'{r:.5g}' for r in profile['curie_crossings_mm']) or 'nincs'
        text+=f"| {time} | {profile['center_c']:.6g} | {profile['surface_c']:.6g} | {fronts} |\n"
    if '62.5' in metrics['profiles']:
        profile=metrics['profiles']['62.5']
        text+=f'''
### Azonos időponthoz tartozó összevetés

A referencia 7(b) ábráján 62,5 s-nál a tengelyhőmérséklet hozzávetőleg 717 °C,
a felületi érték 823–825 °C, a 770 °C-os metszés sugara körülbelül 16 mm.
A mostani értékek ugyanennél az időpontnál: tengely **{profile['center_c']:.6g} °C**,
felület **{profile['surface_c']:.6g} °C**; a metszések a fenti táblában szerepelnek.
Az ábráról olvasott közelítő számok nem új pontos regressziós célértékek.
A permeabilitásprofil alakját és esetleges hullámosságát a 7. és 9. ábrák
megfelelői mutatják; a külön hálófinomítási vizsgálat a térbeli érzékenységet méri.
'''
    (result.output_directory/'assessment.hu.md').write_text(text,encoding='utf-8')
    return metrics
