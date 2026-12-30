"""R-HSA-1358795. USP8 takes the chain off RNF41 and puts it back to work.

PMID 17210635 (Cao et al. 2007, abstract read, MCF7 cells): an NRG1-induced
protein stability cascade through USP8 and Nrdp1, that is RNF41, drives the
down-regulation of ERBB3, and USP8 knockdown suppresses NRG1-induced ERBB3
ubiquitination and degradation. Reactome records the step as the
deubiquitination of RNF41 by phosphorylated USP8.

l09_rnf41_erbb3 said what was missing in its own text: free RNF41 was given
a 2 T lifetime, five times shorter than the usual free-ligase scale, with
the note that the rate absorbs self-ubiquitination and USP8 rescue. Both
are resolved here, and that lumped rate is returned to the ordinary 0.1/T
in its own file, so the two routes are not counted twice.

Free RNF41 spends one charged package from the shared pool of l09_fem1a on
itself. The marked ligase then has two fates that compete: the accessible
USP8 of l11_commd10, shared with the frizzled route of l09_usp8_fzd and the
ENaC return, binds it and cuts the chain, returning RNF41 to the free pool;
or a free proteasome slot of l09_turnover takes it and it is gone.

How the amount available changes. More USP8 means more free RNF41, so more
of it docks surface ERBB3 in l09_rnf41_erbb3 and more receptor is tagged and
lost: the cascade of the paper, where a deubiquitinase ends up lowering a
receptor. Less USP8 leaves the marked ligase to the proteasome and spares
ERBB3. Released partners: USP8 returns at each cut, the slot at processing,
and the chain leaves as one package equivalent in a counter that is not
spendable ubiquitin, as in l09_usp8_fzd, because its length is unresolved.
The ligase is consumed by its own reaction, since catalyst and substrate
are the same molecule there.

Not resolved: the AKT phosphorylation that makes the P-USP8 of the event,
since this cell holds one accessible USP8 pool and no phosphoform; whether
RNF41 marks itself in cis or in trans; and the NRG1 input itself, which
l09_rnf41_active_erbb3 carries separately.

RNF41, USP8 and the packages all start at zero, so the default cell is
unchanged. Supply RNF41 with a package pulse and compare free RNF41,
marked RNF41, surface ERBB3 and free slots as USP8 varies. Count a marked
ligase as one RNF41 and one package. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_rnf41_erbb3 import rnf41
from runs.contributions.l09_usp8_fzd import FrizzledClearance, FrizzledContact
from runs.contributions.l11_commd10 import enzyme as usp8
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelfMarking(Component):
    source = (
        "PMID 17210635 for the cascade and R-HSA-1358795 for the reaction it "
        "reverses; the self-marking itself is what the short lumped lifetime "
        "in l09_rnf41_erbb3 stood for. No rate, site or chain length is "
        "reported. Borrow the 1/(U T) per-package transfer of l09_fem1a, so "
        "at unit ligase and donor the ligase marks itself on the same scale "
        "as it would a client. One package stands for the whole chain, and "
        "cis against trans is not resolved. The ligase is spent here because "
        "it is its own substrate."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * donor,
                 per_cycle=[move(1, ligase, marked), spend(1, donor)], publish_extent=True)


class Usp8RnfContact(FrizzledContact):
    source = (
        "R-HSA-1358795, PMID 17210635. Borrow the l09_usp8_fzd contact "
        "unchanged, 1/(U T) capture and 0.5/T release, for the same enzyme "
        "on a different client. Equal affinity for the two is assumed."
    )


class Usp8RnfRescue(FrizzledClearance):
    source = (
        "Borrow the 1/T cleavage and immediate release of l09_usp8_fzd, "
        "water buffered. The chain leaves as one package equivalent in a "
        "counter rather than as spendable ubiquitin."
    )


marked, held, packages, busy, products = states = tuple(cell.stock(cytosol, key, U) for key in (
    "ub_rnf41", "usp8_ub_rnf41", "rnf41_detached_ubiquitin_packages",
    "proteasome_ub_rnf41", "rnf41_peptide_equivalents",
))
# Free RNF41 keeps its declaration, supply, loss and policy in
# l09_rnf41_erbb3, USP8 its own in l11_commd10, the packages theirs in
# l09_fem1a and the slots theirs in l09_turnover.
parts: tuple[Component, ...] = (
    SelfMarking(ligase=rnf41, donor=donor, marked=marked).named("l09_rnf41_self_marking"),
    Usp8RnfContact(inhibitor=usp8, partner=marked, bound=held).named("l09_usp8_rnf41_contact"),
    Usp8RnfRescue(held=held, enzyme=usp8, restored=rnf41,
                  detached=packages).named("l09_usp8_rnf41_rescue"),
    Delivery(extracted=marked, available=p.free, occupied=busy).named("l09_deliver_ub_rnf41"),
    p.Process(bound=busy, free=p.free, products=products).named("l09_process_ub_rnf41"),
    p.Access(pool=marked).named("l09_ub_rnf41_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(held))
