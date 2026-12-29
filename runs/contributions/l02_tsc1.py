"""Q92574. PMID 29127155 supports TSC1-mediated HSP90 recruitment
of TSC2 and ATPase inhibition. Human complex doi:10.1038/s41467-020-20522-4
supports two TSC1, two TSC2 and one TBC1D7. Assume two sequential client
passes on a TSC1 dimer and rapid membrane access after completion.

Resolve a finite extra client pulse only. Basal delivery and retirement
of completed complexes remain in l09_rheb. No new constitutive source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_rheb import gap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TuberinPass(Component):
    source = (
        "Use one HSP90AA1 dimer per pass, unit capture at reference "
        "inputs and one ATP as in CDC37. Halve effective hydrolysis "
        "to represent inhibition. Assume successful folding per release."
    )
    scaffold: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * scaffold * client * dimer,
                 per_cycle=[move(1, scaffold, held), spend(1, client), spend(1, dimer)])
    release = cycle(rate=turnover * held * atp,
                    per_cycle=[move(1, held, product), form(1, dimer),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


class TscCompletion(Component):
    source = "Allow two client encounters per T and assume 1 T TBC1D7 capture at 1 U."
    client: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    final: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=capture * tetramer * final,
                 per_cycle=[move(1, tetramer, active), spend(1, final)], publish_extent=True)


pair, client, first, partial, second, tetramer, final = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "tsc1_dimer", "tsc2_client", "tsc1_pair_hsp90_tsc2", "tsc1_pair_one_tsc2",
        "tsc1_pair_hsp90_two_tsc2", "tsc1_tsc2_tetramer", "free_tbc1d7",
    )
)
shared = dict(client=client, dimer=empty, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    TuberinPass(scaffold=pair, held=first, product=partial, **shared).named("first_tuberin"),
    TuberinPass(scaffold=partial, held=second, product=tetramer, **shared).named("second_tuberin"),
    TscCompletion(client=client, tetramer=tetramer, final=final, active=gap),
    # Capping here competes with separation and free TBC1D7 loss in l09_tbc1d7.
    Access(pool=tetramer).named("tsc1_tsc2_tetramer_access"),
    Access(pool=final).named("free_tbc1d7_access"),
)
# With fixed TSC1 pairs vary CDK4 load and compare RHEB-GTP depletion.
# Both held states count one dimer. Two ATP spent per new tetramer.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
