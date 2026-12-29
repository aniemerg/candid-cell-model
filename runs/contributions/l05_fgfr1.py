"""P11362. Schlessinger et al., Mol Cell 2000, 2:2:2 FGF2-FGFR1-
heparin structure. Assume two retained HS domains can substitute
for heparin. PMID 9690510 supports Tyr766-dependent PLCG1 activation.
Collapse two Tyr653 activation marks and one accessible Tyr766 mark
into a three-ATP step. Ignore additional receptor marks. Assume one
PLCG1 per dimer, released into the common activated pool after one
transfer. Buffer protons. Protect occupied receptor on this short pulse.

Compare HPSE shedding and ITPKB substrate production at fixed ligand
and varied receptor. Count two retained FGF2 and receptor chains per
dimer, including when docked. Track PLCG1 across all receptor cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_hpse import retained
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_flt1 import free, product, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FgfrOne(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Borrow HPSE ligand encounter and escape scales. Assume stable
    # paired receptors and FLT1 unit transfer rate per ATP at 1 U.
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=on * receptor * ligand, per_cycle=[spend(1, ligand), move(1, receptor, unit)])
    unbind = cycle(rate=off * unit, per_cycle=[form(1, ligand), move(1, unit, receptor)])
    dimerize = cycle(rate=on * unit * unit / 2, per_cycle=[spend(2, unit), form(1, pair)])
    prime = cycle(rate=transfer * pair * atp / 3,
                  per_cycle=[move(1, pair, active), move(3, atp, adp)], publish_extent=True)
    recruit = cycle(rate=on * active * plc, per_cycle=[move(1, active, docked), spend(1, plc)])
    escape = cycle(rate=off * docked, per_cycle=[move(1, docked, active), form(1, plc)])
    signal = cycle(rate=transfer * docked * atp,
                   per_cycle=[move(1, docked, active), form(1, marked), move(1, atp, adp)], publish_extent=True)


surface, unit, pair, active, docked = (
    cell.stock(cytosol, name, U) for name in (
        "surface_fgfr1", "hs_fgf2_fgfr1", "hs_fgf2_fgfr1_dimer", "fgfr1_dimer_py766", "fgfr1_plcg1",
    )
)
parts: tuple[Component, ...] = (
    FgfrOne(receptor=surface, ligand=retained, unit=unit, pair=pair, active=active, docked=docked,
            plc=free, marked=product, atp=atp_c, adp=adp_c),
    Access(pool=surface).named("fgfr1_surface_access"),
    Access(pool=unit).named("fgfr1_unit_access"),
    Access(pool=docked).named("fgfr1_docked_access"),
    synthesis(surface, 0 * U / T, source="Optional mature FGFR1 delivery."),
    degradation(surface, 0.1 / T, source="Assume 10 T free surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, unit, pair, active, docked)}
