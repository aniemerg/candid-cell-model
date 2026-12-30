"""R-HSA-8953499, IMPAD1 (BPNT2) hydrolyses PAP to AMP. This cell has
the cytosolic half of that chemistry in l12_bpnt1, where BPNT1 clears
cytosolic PAP, and it has Golgi PAP as the by-product of every
sulfotransferase it runs (l02_gal3st1, l01_chst7, l02_hs6st3, l12_ust,
l02_dse). That Golgi PAP had one fate only, the SLC35B3 antiport that
trades it for cytosolic PAPS (l11_slc35b3). IMPAD1 is the enzyme that
clears it in the lumen instead.

What limits the step: Golgi PAP, made by the sulfotransferases, and the
active enzyme. How that changes the next use of the product: the two
fates now compete. Every PAP the antiporter carries out brings one PAPS
in, so sulfation continues; every PAP this enzyme hydrolyses does not,
and the sulfotransferases of this cell lose that exchange, which is the
direction reported when the enzyme is lost and PAP accumulates. The
phosphate released joins the shared pool.

Golgi AMP has no consumer in this cell: no luminal nucleotide carrier
or Golgi 5'-nucleotidase is implemented, so it accumulates. That is a
gap rather than a zero, and the honest state of this branch.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_gal3st1 import pap
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_entpd6 import phosphate as phosphate_golgi
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPapHydrolysis(Component):
    source = (
        "R-HSA-8953499 with BPNT2 as catalyst and PMID 23479625 as its "
        "reference, as recalled and not re-read here: the Golgi "
        "3'-phosphoadenosine 5'-phosphatase clears PAP in the lumen, "
        "and losing it leaves PAP behind and impairs sulfation. No "
        "rate is reported. Borrowed: the 1/T per-enzyme turnover and "
        "1 U half point of the cytosolic BPNT1 reaction in l12_bpnt1, "
        "so the two compartments' phosphatases share a scale. "
        "Assumed: one phosphate released per PAP with magnesium and "
        "water buffered, no inositol phosphate substrate in the lumen "
        "unlike BPNT1, and lithium sensitivity left out."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(rate=turnover * active * substrate / (half + substrate),
                      per_cycle=[move(1, substrate, product), form(1, phosphate)],
                      publish_extent=True)


# Owned here: the enzyme and Golgi AMP. Golgi PAP keeps its owner
# (l02_gal3st1) and the phosphate pool keeps l10_nak.
# IMPAD1 and BPNT2 are the same Golgi PAP phosphatase (Q9NX62).
# Use one active cohort for both names. The alternative 2/T estimate from
# l11_bpnt2 can be set on this reaction's turnover parameter.
active = golgi_stock("active_impad1")
product = golgi_stock("amp")
parts: tuple[Component, ...] = (
    LuminalPapHydrolysis(active=active, substrate=pap, product=product,
                         phosphate=phosphate_golgi).named("l06_impad1_pap_hydrolysis"),
    Access(pool=active).named("l06_impad1_active_access"),
    synthesis(active, 0.1 * U / T, source="Borrow the BPNT1 supply, balanced at 1 U."),
    degradation(active, 0.1 / T, source="Borrow the same 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, product: 0 * U}
