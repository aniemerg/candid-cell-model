"""R-HSA-1602454, PMID 2551898 and 7629179. Compare MMP9
and MMP1 maturation at fixed MMP3 with different extracellular
TIMP1 pulses. Each ternary complex holds one of all three chains.
Only released proMMP9 enters the existing processing branches.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l06_mmp9 import mmp3
from runs.contributions.l06_prommp9 import precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InhibitorCapture(ProteoglycanRetention):
    source = (
        "PMID 7629179. Model independent sites for binding precursor "
        "and inhibiting MMP3, with weaker proMMP9 retention after "
        "MMP3 binding. Assume 1/(U T) association and 0.1/T release "
        "as in TIMP2 binding MMP14, raising both ternary exit rates "
        "tenfold for a consistent equilibrium cycle. No direct "
        "ternary cleavage or other TIMP1 targets in this window."
    )


free, latent, inhibited, ternary = states = tuple(
    cell.stock(cytosol, "extracellular_timp1_" + name, U)
    for name in ("free", "prommp9", "mmp3", "prommp9_mmp3")
)
parts: tuple[Component, ...] = (
    InhibitorCapture(core=free, partner=precursor, bound=latent, off=0.1 / T).named("timp1_zymogen"),
    InhibitorCapture(core=free, partner=mmp3, bound=inhibited, off=0.1 / T).named("timp1_stromelysin"),
    InhibitorCapture(core=latent, partner=mmp3, bound=ternary, off=1 / T).named("timp1_trap_mmp3"),
    InhibitorCapture(core=inhibited, partner=precursor, bound=ternary, off=1 / T).named("timp1_rebind_pro"),
    *(Access(pool=s).named("timp1_" + label + "_access")
      for s, label in zip(states, ("free", "latent", "inhibited", "ternary"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
