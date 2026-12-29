"""Q03188. CENP-C limits entry into Mis18-dependent renewal.

PMID 21911481 links old CENP-A chromatin through CENP-C to M18BP1
recruitment. Human kinetochore reconstitution doi:10.1038/nature19333
supports CENP-C contacts with CENP-A and loading factors. Select a
paired cohort, one CENP-C dimer supporting two effective renewal
positions (architecture assumption informed by PMID 42120391).
The old CENP-A scaffold is retained outside the new cargo count.

Reassign vacancy to unprepared positions and compare one versus two
CENP-C chains per two positions. Existing vacancy means CENP-C-ready
as assumed in l07_mis18. Track downstream HJURP release and MIS12
sites. Count one committed chain per prepared position thereafter,
even when CENP-T adds another docking opportunity. Assume no exchange
after capture. Hepatocyte copies do not specify this cycling fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_mis18 import renewal, vacancy
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CenpCDimer(GmncDimer):
    source = "Assume closed nuclear pulse, 1/(U T) pairing and 2 T soluble residence."


class RenewalPreparation(Component):
    source = (
        "Treat paired positions as adjacent, so encounters depend linearly "
        "on positions. Match Mis18 1/T hazard at unit dimer and restrict "
        "this step to the same renewal window."
    )
    pair: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    prepare = cycle(rate=capture * pair * before * (1 - renewal.mitotic),
                    per_cycle=[spend(1, pair), move(2, before, ready)], publish_extent=True)


chain = cell.stock(nucleus, "free_cenpc", U)
pair = cell.stock(nucleus, "cenpc_dimer", U)
before = cell.stock(nucleus, "cenpa_renewal_before_cenpc", U)
parts: tuple[Component, ...] = (
    CenpCDimer(chain=chain, pair=pair),
    RemodelerAccess(pool=pair).named("cenpc_dimer_access"),
    RenewalPreparation(pair=pair, before=before, ready=vacancy),
)
start: dict[Stock, Quantity] = {chain: 0 * U, pair: 0 * U, before: 0 * U}
