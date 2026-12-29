"""Q75N90 FBN3. Fibrillin-3 entering microfibrils through surface furin.

Measured, qualitative (PMID 14962672, human fetal tissues):
fibrillin-3 is found in extracellular microfibrils, with highest
expression in fetal tissues and brain and low postnatal levels.
Hormone activity (GO:0005179) is IBA only, inferred from the
asprosin fragment of FBN1. No receptor, release or glucose effect
has been shown for an FBN3 fragment, so none is modeled.

The physical step that could connect FBN3 to that annotation is
C-terminal processing before deposition. For FBN1 a furin-type cut
is supported and coded in l05_fbn1. Borrow it for FBN3 by homology:
one secreted pro-chain binds the same surface furin, is cut once and
is deposited. The second mechanism is that shared furin. FBN3 holds
convertase that FBN1 and other surface substrates need, so a fetal
FBN3 pulse slows FBN1 maturation and its integrin site exposure.

The C-terminal fragment is counted, one per cut chain, and left
without a consumer. Its fate is unknown, not zero. Deposited FBN3 is
given no integrin site. Pro-chain arrival is conditional at zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_col23_surface import enzyme as furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fibrillin3Cleavage(GlaProcessing):
    source = (
        "Borrowed from l05_fbn1, itself borrowing the GAS6 unit "
        "encounter and 1 T single cut. One convertase is held until "
        "cleavage and returned. A furin cut on FBN3 is assumed by "
        "homology with FBN1 (PMID 9817919), not measured. Water buffered."
    )


class Fibrillin3Deposition(Component):
    source = (
        "PMID 14962672 microfibril localization. Borrow the 2 T "
        "incorporation of mature FBN1 on permissive matrix. No "
        "mixing rule with FBN1 or FBN2 chains is asserted."
    )
    chain: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    deposition = parameter(0.5 / T, nonnegative=True)
    incorporate = flow(source=chain, target=deposited, rate=deposition * chain, publish_total=True)


pro, held, mature, fragment, deposited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_profbn3_c", "profbn3_surface_furin", "soluble_mature_fbn3",
    "fbn3_c_fragment", "matrix_fbn3_microfibril_chains",
))
parts: tuple[Component, ...] = (
    Access(pool=pro).named("l02_profbn3_access"),
    Fibrillin3Cleavage(pro=pro, enzyme=furin, held=held, mature=mature,
                       peptide=fragment).named("l02_fbn3_furin_cut"),
    Fibrillin3Deposition(chain=mature, deposited=deposited).named("l02_fbn3_deposition"),
    synthesis(pro, 0 * U / T, source="Conditional fetal or neural pro-FBN3 secretion."),
    degradation(pro, 0.1 / T, source="Assume a 10 T lifetime for unprocessed extracellular chain."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
