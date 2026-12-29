"""Compare cAMP and ARPP16 marking across DNAJC14 maturation pulses
at fixed extracellular dopamine. Count occupied DRD1 once in receptor
and ligand balances. G alpha olf retains its nucleotide through reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnajc14 import surface
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_adrb1 import AdenylylCyclase, camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class D1Golf(Component):
    source = (
        "PMID 11238742 mouse striatal D1 coupling requires G alpha olf. "
        "Assume effective one-site binding with 1 T residence and unit "
        "association, exchange and reset hazards at unit inputs. Lump "
        "beta-gamma reassociation into hydrolysis. Dopamine is an external "
        "pulse, separate from intracellular monoamine precursor."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    leave = cycle(rate=escape * occupied,
                  per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    load = cycle(rate=exchange * occupied * resting * donor,
                 per_cycle=[move(1, resting, activated), move(1, donor, displaced)])
    reset = cycle(rate=hydrolysis * activated,
                  per_cycle=[move(1, activated, resting), form(1, pi)])


class StriatalCyclase(AdenylylCyclase):
    source = (
        "O95622 RHEA:15389 and PMID 39413138 striatal AC5. Assume "
        "rapid G alpha olf regulation with the existing Gs cyclase "
        "0.5 U half-scale and unit ATP conversion coefficient. Follow "
        "only the incremental stimulated flux at fixed calcium."
    )


ligand, occupied, resting, activated, enzyme = (
    cell.stock(cytosol, name, U) for name in (
        "outside_dopamine", "dopamine_drd1", "golf_gdp", "golf_gtp", "surface_active_adcy5",
    )
)
parts: tuple[Component, ...] = (
    D1Golf(receptor=surface, ligand=ligand, occupied=occupied, resting=resting,
           activated=activated, donor=gtp, displaced=gdp, pi=phosphate_c),
    StriatalCyclase(enzyme=enzyme, signal=activated, atp=atp_c, cyclic=camp, diphosphate=ppi),
    # D1, A2A exchange and GAS2L2 docking (l02_a2a_gas2l2) all draw on Golf-GDP.
    Access(pool=resting).named("golf_gdp_access"),
    synthesis(enzyme, 0 * U / T, source="Optional striatal cyclase pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow surface Gs cyclase lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, occupied, resting, activated, enzyme)}
