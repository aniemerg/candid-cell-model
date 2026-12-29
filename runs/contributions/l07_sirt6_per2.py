"""R-HSA-9960066 and PMID 30782483. SIRT6 stabilizes a PER2 cohort.

Borrow mouse PER2 association and protection direction. The lysine
is unresolved. Keep this optional cohort distinct from l07_per2_k680
and assume K680 already compatible with CRY binding. Reassign part
of a PER2 input to an accessible acetylated pulse. Assume rapid
exchange after deacetylation and a twofold reduction in effective
loss on entry to the existing PER1/2 pool.

At equal NAD compare SIRT6 free and diverted to NOTCH promoters.
Count enzyme and PER2 once each in the intermediate. Release feeds
PER-dependent CLOCK feedback, consuming one NAD, generating one
nicotinamide and returning one acetyl-ADP-ribose. The faster effective
precursor loss includes disposal before commitment to this pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_sirt6 as six, l07_sirt1 as s
from runs.contributions.l07_clock import per
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Per2Reset(six.PromoterReset):
    source = "Borrow SIRT6 1/(U T) association, 2 T residence and NAD-dependent 0.5/(U T) turnover."


acetylated = cell.stock(nucleus, "sirt6_sensitive_acetyl_per2", U)
bound = cell.stock(nucleus, "sirt6_acetyl_per2", U)
parts: tuple[Component, ...] = (
    Per2Reset(enzyme=six.active, marked=acetylated, bound=bound, vacant=per, nad=s.nad,
              nam=s.nicotinamide, acetyl=s.acetyl_adpr),
    RemodelerAccess(pool=acetylated).named("sirt6_per2_access"),
    RemodelerAccess(pool=bound).named("sirt6_bound_per2_access"),
    degradation(acetylated, 0.5 / T, source="Assume 2 T mean lifetime before protection versus 4 T after."),
)
start: dict[Stock, Quantity] = {acetylated: 0 * U, bound: 0 * U}
