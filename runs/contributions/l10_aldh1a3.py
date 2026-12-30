"""All-trans-retinoate production and RAR corepressor exchange.

At equal retinal compare reduction by RDH11 and release of SMRT-HDAC3
from RARB2 sites across ALDH1A3 inputs. One retinal becomes one acid
and one NAD+ becomes NADH. Release returns promoter-bound receptor
and one intact phosphocomplex. Existing basal exchange remains.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_rxra import bound
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l07_ncor2 import occupied
from runs.contributions.l07_pp4 import hdac3_p
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinoateResponse(Component):
    source = (
        "P47895 RHEA:42080. PMID 27759097 human ALDH1A3 apparent Km "
        "9.3 micromolar all-trans-retinal and 4.8 micromolar NAD+. "
        "Use l03_rdh13 retinal scale 10 micromolar/U and l10_nsdhl NAD "
        "scale 100 micromolar/U. Assume independent saturation and 1/T "
        "maximum. PMID 12503607 separates RAR corepressor release from "
        "coactivator binding. Assume rapid nuclear exchange, negligible "
        "sequestration by dilute sites and an added release hazard up "
        "to l07_ncor2 basal 0.5/T with assumed 0.1 U acid midpoint."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    smrt: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    _capacity = turnover * enzyme * nad / (0.048 * U + nad)
    oxidize = cycle(rate=_capacity * aldehyde / (0.93 * U + aldehyde),
                    per_cycle=[move(1, aldehyde, acid), move(1, nad, nadh)], publish_extent=True)
    detach = cycle(rate=release * closed * acid / (0.1 * U + acid),
                   per_cycle=[move(1, closed, site), form(1, smrt)], publish_extent=True)


active = cell.stock(cytosol, "active_aldh1a3", U)
acid = cell.stock(cytosol, "all_trans_retinoate", U)
reaction = RetinoateResponse(enzyme=active, aldehyde=retinal, acid=acid, nad=nad, nadh=nadh,
                             closed=occupied, site=bound, smrt=hdac3_p)
# ALDH1A3 forms a 4-chain enzyme. Mature ALDH1A3 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh1a3_assembly = homomer(
    "ALDH1A3", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P47895 (ALDH1A3), RHEA:42080. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=occupied).named("rar_smrt_access"),
    synthesis(aldh1a3_assembly.chain, 0 * U / T, source="Optional retinal-oxidizing cohort."),
    degradation(active, 0.05 / T, source="Assume 20 T mean lifetime as for NSDHL."),
)
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U}
parts = (*parts, *aldh1a3_assembly.parts)
start.update(aldh1a3_assembly.start)
