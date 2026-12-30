"""Q86T90 (KIAA1328, hinderin). At matched free SMC1A and SMC3 vary
hinderin and compare SMC1A:SMC3 hinge dimers formed, RAD21-free cohesin
complements reaching closure (l07_cohesin_reset), free RAD21 drawn,
and bare centromeric rings offered to ESCO2. Hinderin holds one SMC3
by its hinge and returns it unchanged. It does not bind SMC1A.

Two kinds of evidence are kept apart. Physical interaction: hinderin
binds the SMC3 hinge region (two-hybrid, mapped to its terminal
globular domains, and recovered with SMC3 from cell lysates).
Demonstrated change: ectopic hinderin lowers the SMC1:SMC3 interaction
in cells. Postulated only by the authors: less SMC3 for larger
complexes. No effect on cohesin ATPase, loading or cohesion is shown,
so no rate of the ring modules is altered, and the only modeled effect
is SMC3 kept from pairing while held.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_cohesin_reset import recycled
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HingePairing(Component):
    source = (
        "PMID 15656913 (Patel and Ghiselli 2005) SMC1 and SMC3 dimerize "
        "at their central hinge regions. No human rate is reported. "
        "Assumed: 1/(U T) pairing at unit subunits, 0.02/T separation "
        "for a stable hinge dimer, and 1/T joining of the RAD21-free "
        "complement that l07_cohesin_reset closes with RAD21. That "
        "complement also carries STAG2, which has no free stock in "
        "this cell: STAG2 joins from an untracked buffered supply, so "
        "STAG2 totals grow by one per joined dimer. Replace when a "
        "free STAG2 stock exists. Placed in the nucleus with the ring "
        "modules. Where the subunits first pair is not resolved."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.02 / T, nonnegative=True)
    joining = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=pairing * one * three,
                 per_cycle=[spend(1, one), spend(1, three), form(1, dimer)], publish_extent=True)
    part = cycle(rate=separation * dimer,
                 per_cycle=[spend(1, dimer), form(1, one), form(1, three)])
    mature = flow(source=dimer, target=complement, rate=joining * dimer, publish_total=True)


class HingeHold(TransContact):
    source = (
        "PMID 15656913 (human cDNA screen, cell lysates, transfected "
        "cells) hinderin binds the SMC3 hinge, not SMC1, and its "
        "ectopic expression lowers SMC1:SMC3 interaction. No affinity "
        "or stoichiometry is reported. Assumed: 1:1, 1/(U T) capture "
        "and 2 T residence from the borrowed contact class, and held "
        "SMC3 cannot pair. Only free SMC3 is captured, so hinderin "
        "does not open formed dimers or rings."
    )


# Owned here: free SMC1A, free SMC3, their hinge dimer, hinderin and its
# SMC3-holding form. The RAD21-free complement keeps its owner.
smc1a, smc3, dimer, hinderin, held = states = tuple(
    cell.stock(nucleus, label, U)
    for label in ("free_smc1a", "free_smc3", "smc1a_smc3_hinge_dimer", "free_hinderin", "hinderin_smc3")
)
parts: tuple[Component, ...] = (
    HingePairing(one=smc1a, three=smc3, dimer=dimer, complement=recycled).named("l06_kiaa1328_hinge_pairing"),
    HingeHold(receptor=hinderin, sites=smc3, occupied=held).named("l06_kiaa1328_smc3_hold"),
    Access(pool=smc1a).named("l06_kiaa1328_free_smc1a_access"),
    Access(pool=smc3).named("l06_kiaa1328_free_smc3_access"),
    Access(pool=hinderin).named("l06_kiaa1328_free_hinderin_access"),
    synthesis(smc1a, 0 * U / T, source="Optional SMC1A supply. No Translation makes it yet."),
    synthesis(smc3, 0 * U / T, source="Optional SMC3 supply. No Translation makes it yet."),
    synthesis(hinderin, 0 * U / T, source="Optional hinderin supply. No Translation makes it yet."),
    degradation(smc1a, 0.1 / T, source="Assume 10 T lifetime for unpaired SMC1A. Paired forms protected."),
    degradation(smc3, 0.1 / T, source="Assume 10 T lifetime for unpaired, unheld SMC3."),
    degradation(hinderin, 0.1 / T, source="Assume 10 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_smc1a = measured_lifetime("SMC1A", smc1a)
parts = life_smc1a.renew(parts)
start.update(life_smc1a.start)
