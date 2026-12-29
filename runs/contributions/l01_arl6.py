"""Couple the NPHP5 BBS2 cohort to TULP3-dependent receptor traffic.

Restrict this pulse to intact BBSomes and SSTR3 under sustained activation.
Compare free ciliary receptor with and without a finite ARL6-GTP cohort.
Count coated receptor and exported receptor in the TULP3 tracer balance.
Count one BBS2 and one GTP-bound ARL6 per primed or loaded coat.
Both are unavailable for GPR161 capture while reserved. Return BBS2 to the base
after passage. Track exit beyond the transition zone, not surface reuse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nphp5 import inside, waiting
from runs.contributions.l11_tulp3 import inside as receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CargoCoat(Component):
    source = (
        "R-HSA-5624126 identifies the partners. PMID 25402481 resolves "
        "GTP-selective ARL6 recruitment through BBS1. Allow membrane "
        "priming before SSTR3, with assumed 2 T dwell before escape. "
        "For direction follow "
        "PMID 29483145, ARL6-dependent BBSome exit of activated receptors. "
        "Assume one active switch, one coat equivalent and one GPCR per "
        "event, permissive IFT and one hydrolysis at uncoating. Borrow "
        "TULP3 1 T loading at unit inputs and 2 T passage. Limit free "
        "coat use to two pools per T including empty return."
    )
    available: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    exits = share(primed, capacity=ceiling * primed, grant=proportional)
    loading = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    passage = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=loading * available * switch,
                  per_cycle=[spend(1, available), spend(1, switch), form(1, primed)])
    detach = cycle(rate=escape * primed,
                   per_cycle=[spend(1, primed), form(1, available), form(1, switch)])
    capture = cycle(rate=loading * primed * cargo,
                    per_cycle=[spend(1, primed), spend(1, cargo), form(1, coated)])
    export = cycle(
        rate=passage * coated,
        per_cycle=[spend(1, coated), form(1, basal), form(1, released), form(1, inactive), form(1, pi)],
        publish_extent=True,
    )


switch = cell.stock(cilium, "arl6_gtp", U)
primed = cell.stock(cilium, "arl6_gtp_bbsome_primed", U)
coated = cell.stock(cilium, "arl6_gtp_bbsome_sstr3", U)
inactive = cell.stock(cytosol, "basal_arl6_gdp", U)
released = cell.stock(cytosol, "periciliary_sstr3", U)
route = CargoCoat(available=inside, cargo=receptor, switch=switch, primed=primed, coated=coated,
                  basal=waiting, released=released, inactive=inactive, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (switch, primed, coated, inactive, released)}
