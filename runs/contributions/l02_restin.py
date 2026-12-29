"""R-HSA-2168038. Release of restin and competition for fibulin-4.

PMC7852327 and PMID 10049780 motivate a conditional extracellular
cleavage boundary. No specific protease assigned. Assume rapid
remaining glycan processing after site presentation. Keep the
released C-terminal domain separate from the GAG-bearing backbone.
PMID 17324935 binding assays with mouse proteins support contacts
of fibulin-4 with restin and type IV. Apply to human alpha112 before
assembly. Select a single accessible contact per EFEMP2, omitting
potential simultaneous binding. No tissue abundance inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_col15a1 import presented
from runs.contributions.l02_col4a1 import secreted as iv
from runs.contributions.l02_dcn import DecorinAccess
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RestinRelease(Component):
    source = (
        "Use an externally specified cleavage hazard, off by default. "
        "Compare 0.1/T as for matrix MMP2 turnover only when cleavage "
        "is assumed. Pool three terminal cuts per completed trimer."
    )
    intact: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    cleavage = parameter(0 / T, nonnegative=True)
    release = cycle(rate=cleavage * intact, per_cycle=[move(1, intact, residual), form(3, domain)],
                    publish_extent=True)


class FibulinContact(ProteoglycanRetention):
    source = "Match decorin 1/(U T) binding and 4 T residence for both ligands."


intact, residual, domain, free, held, occupied = states = tuple(
    cell.stock(cytosol, "matrix_" + name, U) for name in (
        "col15a1_secreted", "col15a1_remainder", "restin", "efemp2", "efemp2_restin", "efemp2_iv",
    )
)
parts: tuple[Component, ...] = (
    SurfaceDelivery(arrived=presented, exposed=intact).named("col15a1_secretion"),
    RestinRelease(intact=intact, residual=residual, domain=domain),
    DecorinAccess(core=free).named("efemp2_access"),
    FibulinContact(core=free, partner=domain, bound=held).named("efemp2_restin_binding"),
    FibulinContact(core=free, partner=iv, bound=occupied).named("efemp2_iv_binding"),
    synthesis(free, 0 * U / T, source="Optional processed EFEMP2 delivery."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime like COMP."),
)
# Compare IV assembly at fixed EFEMP2 pulse across release rates.
# Domain plus held equals three times residual from intact input.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
