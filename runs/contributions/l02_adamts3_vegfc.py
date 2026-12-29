"""O15072 ADAMTS3. A second client beside the type II N-propeptide.

PMID 24552833 (293T cells, conditioned media and mouse models):
ADAMTS3 removes the N-terminal propeptide from pro-VEGF-C, giving
the mature form, and CCBE1, which has no protease activity of its
own, enhances that cleavage (GO:0004175 and GO:0010573, IDA). No
rate constant or fold enhancement is taken from that work.

l02_col2a1 already lets extracellular active ADAMTS3 process pN
collagen II, holding one enzyme per trimer while it works. Here the
same free enzyme converts a pro-VEGF-C dimer into the mature dimer
that l06_vegfc offers to VEGFR2. A heavy pN-II load ties up ADAMTS3
and slows VEGF-C activation, and without ADAMTS3 the pro form
stays out of the receptor pool. Pro-VEGF-C and CCBE1 arrive only as
conditional inputs at zero.

One cycle makes both N-terminal cuts on a dimer: one pro dimer in,
one mature dimer and two propeptides out. The pro form is assumed
already cut at its C-terminal furin site. Count VEGF-C dimers
across pro, mature free, receptor-bound and lost forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_col2a1 import alternative as adamts3
from runs.contributions.l06_vegfc import ligand as mature
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VegfcActivation(Component):
    source = (
        "Assumed rates. 1/(U T) at unit free enzyme and dilute "
        "substrate, the encounter scale of ADAMTS3 on pN collagen II. "
        "CCBE1 is read as a retained cofactor adding up to fourfold "
        "at a 1 U half-response, an illustrative size for a "
        "qualitative enhancement. The enzyme is read and retained. "
        "Water buffered. Plasmin and other activators omitted."
    )
    enzyme: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    propeptide: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    boost = parameter(4, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=activity * enzyme * pro * (1 + boost * cofactor / (half + cofactor)),
        per_cycle=[move(1, pro, mature), form(2, propeptide)],
        publish_extent=True,
    )


pro, ccbe1, propeptide = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_pro_vegfc_dimer", "matrix_ccbe1", "vegfc_n_propeptide",
))
parts: tuple[Component, ...] = (
    Access(pool=pro).named("l02_pro_vegfc_access"),
    VegfcActivation(enzyme=adamts3, cofactor=ccbe1, pro=pro, mature=mature,
                    propeptide=propeptide).named("l02_adamts3_vegfc_activation"),
    synthesis(pro, 0 * U / T, source="Conditional secretion of furin-processed pro-VEGF-C."),
    degradation(pro, 0.1 / T, source="Assume a 10 T extracellular lifetime for the pro form."),
    synthesis(ccbe1, 0 * U / T, source="Conditional matrix CCBE1 from a neighbouring source."),
    degradation(ccbe1, 0.05 / T, source="Assume a 20 T matrix lifetime, as for free ADAMTS3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
