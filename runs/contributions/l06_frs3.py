"""O43559, PMID 9660748. At matched FGF2 and surface FGFR1
compare PLCG1 recruitment and HRAS exchange over FRS3 supply.
Count two FGF2 and receptor chains in each retained dimer and
one additional phosphate per marked adaptor. Return receptor
without losing its prior marks. Count GRB2:SOS1 across free,
engaged and delivered states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_fgfr1 as receptor
from runs.contributions.l07_egfr_mek2 import soluble, gef, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access


class FrsDocking(Component):
    source = (
        "PMID 16697063 FGF-dependent FRS3 phosphorylation and "
        "GRB2 association in neurotrophin signaling. Extrapolate "
        "GRB2:SOS1 recruitment to FGF2-activated FGFR1. Assume "
        "one sequential docking opportunity while free of PLCG1, "
        "one effective adaptor mark, 1/T at unit inputs as in "
        "l05_fgfr1. Reset after 1 T with SOS1 retained at membrane "
        "as in l07_egfr_mek2. No inference of ERK response magnitude."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=priming * receptor * adaptor * atp,
                 per_cycle=[move(1, receptor, engaged), spend(1, adaptor), move(1, atp, adp)])
    capture = cycle(rate=docking * engaged * cargo,
                    per_cycle=[move(1, engaged, loaded), spend(1, cargo)])
    abort = cycle(rate=reset * engaged,
                  per_cycle=[move(1, engaged, receptor), form(1, adaptor), form(1, pi)])
    deliver = cycle(rate=reset * loaded,
                    per_cycle=[move(1, loaded, receptor), form(1, adaptor), form(1, pi),
                               form(1, delivered)], publish_extent=True)


free, engaged, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "lipid_anchored_frs3", "fgfr1_frs3_py", "fgfr1_frs3_py_grb2_sos1",
))
parts: tuple[Component, ...] = (
    FrsDocking(receptor=receptor.active, adaptor=free, engaged=engaged, cargo=soluble,
               loaded=loaded, delivered=gef, atp=receptor.atp_c, adp=receptor.adp_c, pi=phosphate_c),
    Access(pool=free).named("frs3_free_access"),
    synthesis(free, 0 * U / T, source="Optional membrane adaptor supply."),
    degradation(free, 0.1 / T, source="Match free receptor 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
