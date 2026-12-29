"""CHP1 supply decides how much surface NHE1 can exchange.

UPB-P19634-Q99653 (UniProtKB 2026_04, P19634 SUBUNIT). PMID 11350981
(Pang 2001, exchanger mutants and CHP depletion): losing CHP binding
cut Na+/H+ exchange by more than 90%, so CHP is an essential cofactor.
PMID 15035633 (Pang 2004, hamster cell line): a binding-defective NHE1
also showed an acidic shift of about 0.7 pH unit, and CHP1 on NHE1
always carries two Ca2+ (apparent Kd about 2 nM in the complex against
about 90 nM alone). PMID 17050540 gives the solution structure of the
NHE1 cytoplasmic helix in CHP1.

l08_nhe1 counts only CHP1-associated sites and supplies them whole.
Resolve the step before that: a CHP1-free surface exchanger and a
cytosolic CHP1 pool that join reversibly. Akt, RSK and ROCK2 marking
in l08 act on the associated sites only, so CHP1 supply now sits
upstream of those routes, of sodium entry seen by the Na/K pump and of
proton export seen by MCT.

Reconcile locations: CHP1 is listed as nuclear and NHE1 at the plasma
membrane. Count the cytosolic, membrane-accessible CHP1 here. Nuclear
shuttling and CHP1's other partners are outside this module.

Hepatocyte totals (PMID 35579278 EV2 Table 3): NHE1 6.14e3 (row 3711)
and CHP1 4.66e5 copies (row 8437), about 76 CHP1 per NHE1. Use that
only to justify a default in which CHP1 is not limiting. It sets no U.
CHP1 half-lives of 56.264 and 55.069 h in non-dividing hepatocytes
(PMID 29449567 Data 2 row 869) show a long-lived protein. No hours
to T mapping is made.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorBinding(Component):
    source = (
        "One CHP1 per exchanger chain (PMID 17050540 complex). Assumed: "
        "1/(U T) association and a 100 T mean residence, long against "
        "the 10 T surface lifetime, for a cofactor that copurifies and "
        "is called essential. No Kd for the pair is in the cited "
        "abstracts. The two structural Ca2+ ions stay on CHP1 and are "
        "not debited from exchangeable calcium. Only unmarked "
        "associated sites release CHP1. Marked sites keep theirs."
    )
    bare: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.01 / T, nonnegative=True)
    join = cycle(
        rate=association * bare * cofactor,
        per_cycle=[spend(1, bare), spend(1, cofactor), form(1, associated)],
        publish_extent=True,
    )
    part = cycle(
        rate=dissociation * associated,
        per_cycle=[spend(1, associated), form(1, bare), form(1, cofactor)],
    )


class BareExchange(nhe.SurfaceExchange):
    source = (
        "PMID 11350981: more than 90% lower exchange without CHP. Use "
        "one tenth of the associated turnover as the upper bound of "
        "that measurement. The 0.7 unit acidic shift of PMID 15035633 "
        "is not represented because l08_nhe1 omits the pH response."
    )


bare = cell.stock(cytosol, "surface_nhe1_chp1_free_sites", U)
cofactor = cell.stock(cytosol, "cytosolic_chp1", U)
parts: tuple[Component, ...] = (
    CofactorBinding(bare=bare, cofactor=cofactor, associated=nhe.active).named(
        "l12b_nhe1_chp1_binding"),
    BareExchange(carrier=bare, ni=nhe.sodium_in, no=nhe.sodium_out, hi=nhe.h_in,
                 ho=nhe.h_out, turnover=0.09 / T).named("l12b_nhe1_chp1_free_exchange"),
    # Binding and retirement both draw on each new pool. nhe.active keeps
    # the policy l08_nhe1 already publishes.
    Access(pool=bare).named("l12b_nhe1_chp1_free_access"),
    Access(pool=cofactor).named("l12b_cytosolic_chp1_access"),
    degradation(bare, 0.1 / T, source="Borrow the associated NHE1 surface lifetime of 10 T. "
                "Faster loss without CHP1 is not assumed."),
    synthesis(cofactor, 0.02 * U / T, source="Assume balanced supply at 1 U free CHP1."),
    degradation(cofactor, 0.02 / T, source="Assume a 50 T lifetime, five times surface NHE1. "
                "Long-lived in hepatocytes (PMID 29449567), no T mapping."),
)
# Compare sodium entry, proton export and Ser648 marking after equal NHE1
# pulses supplied as associated or as CHP1-free sites, with CHP1 supply on
# or off. NHE1 total adds the free sites to the l08 balance. CHP1 total is
# free plus one per associated or marked site. CHP1 on sites retired by
# l08_nhe1 leaves with them. Default CHP1 is in excess, as in hepatocytes.
start: dict[Stock, Quantity] = {bare: 0 * U, cofactor: 1 * U}
