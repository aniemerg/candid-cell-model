"""P21810. Biglycan enters the matrix pool by BMP1 removal of its
propeptide.

PMID 10896944 (Scott 2000, purified enzymes and mouse embryo
fibroblasts): BMP-1 cuts probiglycan at one site, removing the
N-terminal propeptide and leaving the mature N-terminus found in
tissue. Mammalian Tolloid and mTLL-1 have low but detectable activity.
Bmp1-null fibroblasts make mostly unprocessed probiglycan and cells
lacking both Bmp1 and Tll1 make only the unprocessed form. Borrowed
from mouse. No kinetic constants in the abstract.

Entry. matrix_biglycan in l02_bgn had no source. A folded,
glycanated ER pro-form now leaves on shared COPII, reaches the
outside and meets extracellular BMP1 or TLL1. Each enzyme is held
while bound and returns with the products, so probiglycan load is
seen by procollagen, pro-LOX, perlecan and myostatin processing. One
cut yields one mature biglycan for the collagen II, III and VI
contacts, TGF-beta and ApoB retention, and one propeptide.
Exit stays with the owners that already remove mature biglycan
(l02_adamts9, l02_htra3). Unprocessed pro-form is assumed not to
count as matrix biglycan and leaves slowly.

Compare mature biglycan, its collagen contacts, free BMP1 and active
LOX at matched pro-form supply with BMP1 present, absent, and absent
with TLL1 only. Glycosaminoglycan chain addition is permissive here
and not debited from the Golgi linker pools. The packet's hepatocyte
abundance (1.25e5 copies per cell, Niu et al. PMID 35579278) is not
converted to an extracellular amount, as in l02_bgn. Nothing happens
without the optional ER supply. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l02_bgn import bgn
from runs.contributions.l02_tectb import delivery
from runs.contributions.l02_tolloid import tll1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PropeptideRemoval(Component):
    source = (
        "PMID 10896944. Borrow the 1/(U T) BMP1 capture and 1 T bound "
        "cleavage used for perlecan. For TLL1 the instance sets capture "
        "to 0.1/(U T), an assumed value for low but detectable activity. "
        "Mammalian Tolloid is not resolved from the BMP1 cohort. One "
        "cut, buffered water, enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * precursor,
                 per_cycle=[spend(1, enzyme), move(1, precursor, held)])
    split = cycle(rate=turnover * held,
                  per_cycle=[move(1, held, mature), form(1, peptide), form(1, enzyme)],
                  publish_extent=True)


pro, membrane = delivery("probiglycan", "outside")
by_bmp1, by_tll1, peptide = states = tuple(cell.stock(cytosol, label, U) for label in (
    "extracellular_bmp1_probiglycan", "extracellular_tll1_probiglycan",
    "extracellular_biglycan_propeptide",
))
parts: tuple[Component, ...] = (
    synthesis(pro[0], 0 * U / T, source="Optional folded ER probiglycan supply. Rate not supplied."),
    *membrane,
    Access(pool=pro[-1]).named("l02b_outside_probiglycan_access"),
    PropeptideRemoval(enzyme=bmp1, precursor=pro[-1], held=by_bmp1, mature=bgn,
                      peptide=peptide).named("l02b_bmp1_probiglycan"),
    PropeptideRemoval(enzyme=tll1, precursor=pro[-1], held=by_tll1, mature=bgn,
                      peptide=peptide, capture=0.1 / (U * T)).named("l02b_tll1_probiglycan"),
    degradation(pro[-1], 0.05 / T, source="Borrow the 20 T extracellular BMP1 lifetime."),
)
# Each held state counts one enzyme and one pro-form. Pro-form,
# held, mature and its complexes share one core lineage. One
# propeptide per mature biglycan made here.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*pro, *states)}
