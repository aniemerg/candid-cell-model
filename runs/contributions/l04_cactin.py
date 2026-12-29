"""PMID 28062851, human cell assays. Cactin functionally associates
with DHX8 and SRRM2 in splicing. PMID 35705093 motivates resolving
the Cactin contribution at pre-C*-II. For a supplemental cohort
assume reversible recruitment of unpaired SRRM2 to Cactin followed
by handoff with the other late partners to the DHX8-bearing stage.
Direct contact, order and exact SRRM2 release timing are unresolved.

Compare matched supplemental Cactin at low and unit SRRM2 for
SRRM1 assembly and free SLU7. Each delivered Cactin and FAM32A:
PRKRIP1 allotment enters the existing second-step inventory, returning
as one matched set after P. No duplicate DHX8 capture or ATP debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_pre_star as late, l04_srrm2 as sr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CactinHandoff(Component):
    source = "Assume one effective unit of each and 1 T recruitment at unit inputs as for pre-C*-II."
    particle: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    slu7: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    addition = parameter(1 / (U * U * U * T), nonnegative=True)
    recruit = cycle(rate=addition * particle * paired * remaining * slu7,
                    per_cycle=[move(1, particle, product), spend(1, paired), spend(1, remaining),
                               spend(1, slu7), form(1, factor)], publish_extent=True)


free, paired, remaining = (cell.stock(nucleus, key, U) for key in
                           ("available_cactin", "cactin_srrm2", "fam32a_prkrip1_sets"))
parts: tuple[Component, ...] = (
    Access(pool=sr.large).named("unpaired_srrm2_access"),
    Access(pool=paired).named("cactin_srrm2_access"),
    Access(pool=late.complete).named("pre_star_ii_demand"),
    # Assume SRRM1-like 2/(U T) association and 2 T residence before delivery.
    CapPartner(cap=free, partner=sr.large, occupied=paired).named("cactin_srrm2_pair"),
    CactinHandoff(particle=late.complete, paired=paired, factor=sr.large, remaining=remaining,
                  slu7=late.post.slu7, product=late.second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, paired, remaining)}


# PMID 28502770 places the PRKRIP1 helix between U2 and the catalytic
# center. PMC6386133 resolves FAM32A in human step II. Reserve one of
# each for the same pre-C*-II delivery. This represents matching two
# inputs, with no binary affinity inferred. Allow cancellation before
# commitment. Borrow unit recruitment and a 2 T reservation lifetime.
# At matched FAM32A and Cactin, compare limiting PRKRIP1 for occupied
# SRRM2 and DHX8 residence. Include remaining, pre-C*-II through P
# and returned matched sets in both late-factor balances.
prkrip1 = cell.stock(nucleus, "available_prkrip1", U)
fam32a = cell.stock(nucleus, "available_fam32a", U)
parts += (
    Access(pool=remaining).named("fam32a_prkrip1_access"),
    CapPartner(cap=prkrip1, partner=fam32a, occupied=remaining,
               association=1 / (U * T)).named("reserve_step_two_factors"),
)
start.update({prkrip1: 0 * U, fam32a: 0 * U})
