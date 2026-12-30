"""Load manganese onto apo ACC1 before HLCS can biotinylate it.

R-HSA-2993814 gives HLCS the species ACACA:Mn2+, so the incoming
partner that limits biotinylation of ACC1 is the divalent cofactor, not
the chain. UniProt Q13085 annotates two manganese ions per subunit on
the biotin carboxylase domain, inferred by similarity to the bacterial
carboxylase and not measured on the human protein, so the 2:1
stoichiometry here is borrowed. l05_acaca owns the ACC1 species and now
feeds its HLCS transfer from the metal-loaded form; this module owns
the loading, the release back to bare apo, and the return of ions
carried out on retired enzyme.

The ions come from the shared cytosolic manganese pool declared in
l09_tmem165, which SPCA1 (l08_spca1) and SPCA2 (l11_atp2c2) pump into
the Golgi. That pool already carries one access policy, in l11_atp2c2,
so none is added here. Sequestering manganese on ACC1 is what another
component sees: at fixed TMEM165 import it lowers the free pool those
pumps draw on, and in the other direction a pump-driven fall in free
manganese holds apo ACC1 unloaded, keeping HLCS-bound biotinyl-AMP for
ACC2 (l06_hlcs_acc2) and the PCCA precursor instead, and withholding
malonyl-CoA from FASN and ELOVL6 (l05_elovl6).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_acaca import apo, metalled
from runs.contributions.l09_tmem165 import mn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcacaMetalLoading(Component):
    source = (
        "No human ACC1 metal affinity is published, so borrow the "
        "half-occupancy from the purified human SPCA2 manganese "
        "activation midpoint, 0.06 micromolar (PMID 30923126), which is "
        "0.0006 U at the 100 micromolar per U scale l09_tmem165 sets. "
        "Occupancy is hyperbolic in free manganese rather than squared: "
        "the two sites of Q13085 are treated as filling together, since "
        "no cooperativity is reported. Assume a 1/T loading maximum at "
        "unit apo and a tenfold slower 0.1/T return, an assumed exchange "
        "that keeps loading favourable without fixing a true Kd. Both "
        "ions stay with the subunit through biotinylation and catalysis, "
        "so they are counted in a held pool rather than spent."
    )
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    half = parameter(0.0006 * U, nonnegative=True)
    on = parameter(1 / T, nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on * apo * free / (half + free),
        per_cycle=[move(1, apo, loaded), move(2, free, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * loaded,
        per_cycle=[move(1, loaded, apo), move(2, held, free)],
        publish_extent=True,
    )


class AcacaMetalRecovery(Component):
    source = (
        "Proteolysis frees the cofactor. Return held ions at the same "
        "measured ACACA loss coefficient l05_acaca retires apo and holo "
        "enzyme with (41.907 and 47.59 h, PMID 29449567 row 42, 10 min "
        "per T), so manganese does not accumulate on protein that has "
        "already left. This lumps the Ser80-marked form of l06_acc1_s80 "
        "and the protected carboxybiotin intermediate with the rest; "
        "each holds its two ions until the same average retirement."
    )
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recovery = parameter(0.693147 / (44.7485 * 6 * T), nonnegative=True)
    recycle = cycle(rate=recovery * held, per_cycle=[move(1, held, free)], publish_extent=True)


held = cell.stock(cytosol, "acaca_held_mn", U)
parts: tuple[Component, ...] = (
    AcacaMetalLoading(apo=apo, loaded=metalled, free=mn, held=held).named("l08_acaca_mn_loading"),
    AcacaMetalRecovery(held=held, free=mn).named("l08_acaca_mn_recovery"),
)
# Manganese accounting: every ion leaving the cytosol here is in held,
# and held drains only back to the cytosol, so the cell total is
# unchanged by loading. Two ions per subunit means held equals twice the
# metal-loaded, biotinylated, carboxybiotin and Ser80-marked ACC1 counted
# together, until recovery returns them.
# Illustrative comparison, not a prediction: hold TMEM165 import and the
# apo-ACC1 pulse of l05_acaca fixed and vary SPCA1 activity, then read
# malonyl-CoA formation and Golgi manganese together. Implemented
# without execution; no run has exercised this.
start: dict[Stock, Quantity] = {held: 0 * U}

parts = (*parts, *shared_draws(held))
