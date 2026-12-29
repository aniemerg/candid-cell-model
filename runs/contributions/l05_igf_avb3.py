"""P05019 GO:0035867, PMID 19578119. Direct alphaVbeta3
binding to IGF1 and ternary complex formation motivate a second
route to receptor phosphorylation. Restrict to liganded IGF1R
engaging matrix-free talin-bound integrin. No requirement that
all signaling pass through this cohort.

Compare fibronectin capture and IRS1 marking after a SYT10 pulse
at different levels of available integrin. Count one IGF1 and
one assembled IGF1R, one integrin and one talin in the bridge.
After activation retain the ligand in l06_igf1r.active, with
one ATP spent and integrin returned to l02_tenascin.engaged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_igf1r as igf
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntegrinBridge(Component):
    source = (
        "Use CHO ligand-binding evidence qualitatively. Assume "
        "1/(U T) encounter and 0.5/T escape as for fibronectin, "
        "twice the basal IGF1R activation rate when bridged and "
        "rapid integrin release upon phosphorylation. No measured "
        "enhancement factor or simultaneous matrix engagement."
    )
    receptor: Stock = reads_amount(U)
    integrin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * receptor * integrin,
                 per_cycle=[move(1, receptor, held), spend(1, integrin)])
    off = cycle(rate=escape * held, per_cycle=[move(1, held, receptor), form(1, integrin)])
    activate = cycle(rate=transfer * held * atp,
                     per_cycle=[move(1, held, active), form(1, integrin), move(1, atp, adp)],
                     publish_extent=True)


held = cell.stock(cytosol, "talin1_avb3_igf1_igf1r", U)
parts: tuple[Component, ...] = (
    IntegrinBridge(receptor=igf.bound, integrin=engaged, held=held, active=igf.active,
                   atp=igf.atp_c, adp=igf.adp_c),
    Access(pool=igf.bound).named("igf1_liganded_receptor_access"),
    Access(pool=held).named("igf1_avb3_bridge_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
