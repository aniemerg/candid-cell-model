"""P62834 RHEA:19669. PMID 21633110 links active Rap1 to KRIT1
release from microtubules. Restrict the added cohort to membrane-
accessible lattice and assume RAP1A captures KRIT1 during detachment.
l12_krit_tracks represents residual background without this pulse.
No physical migration of the lattice. Water and protons buffered.

Compare free lattice and KRIT1 available for ICAP1 after equal
RAP1A input with varied exchange. Include KRIT1 held on GTP-RAP1A
and one bound nucleotide per loaded protein. Each hydrolysis returns
one phosphate. Expose only nucleotide-free RAP1A to turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit_tracks import occupied, sites, krit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RapRelease(Component):
    source = __doc__
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Assume unit encounter scale as for lattice capture. Fold GEF
    # into GDP release and GAP into 2 T mean GTP residence.
    association = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    reload = cycle(rate=association * apo * triphosphate,
                   per_cycle=[move(1, apo, active), spend(1, triphosphate)])
    extract = cycle(rate=association * active * lattice,
                    per_cycle=[move(1, active, bound), spend(1, lattice), form(1, site)], publish_extent=True)
    idle = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, spent), form(1, pi)])
    release = cycle(rate=hydrolysis * bound,
                    per_cycle=[move(1, bound, spent), form(1, mobile), form(1, pi)], publish_extent=True)
    unload = cycle(rate=exchange * spent, per_cycle=[move(1, spent, apo), form(1, diphosphate)])


apo, active, idle, bound = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_rap1a_apo", "membrane_rap1a_gtp", "membrane_rap1a_gdp", "rap1a_gtp_krit1",
    )
)
parts: tuple[Component, ...] = (
    RapRelease(apo=apo, active=active, spent=idle, bound=bound, lattice=occupied, site=sites,
               mobile=krit, triphosphate=gtp, diphosphate=gdp, pi=phosphate_c),
    Access(pool=apo).named("apo_rap1a_access"),
    Access(pool=active).named("active_rap1a_access"),
    Access(pool=occupied).named("krit1_lattice_release_access"),
    synthesis(apo, 0 * U / T, source="Optional lipidated RAP1A delivery before loading."),
    degradation(apo, 0.1 / T, source="Assume 10 T exposed lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, active, idle, bound)}
