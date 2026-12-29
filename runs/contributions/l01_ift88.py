"""Supply IFT88 to complete the pre-existing IFT-B1 cohort.

Q13099. doi:10.1038/s41594-022-00905-5 resolves contacts of IFT88
with IFT52 and the B2 interface in anterograde trains. PMID 29903877
supports the kinesin-II-facing tetramer. Borrow this architecture
for human B1. Assume one compatible IFT52-containing complement,
including IFT70 and IFT74/81, per IFT88. Effective completion does
not assert late recruitment in an obligate assembly sequence.

Replace a preloaded B1 pulse with matched free subunits. Vary IFT88
at fixed complement and B2. Follow kinesin departure and LRRC56 capture
on launch sites. Each completed B1 and each derived slot retains one
IFT88, including slots engaged by dynein assembly factors. Do not
count launch turnover as consumption of the site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_iftb import IftBJoining, b1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B1Completion(IftBJoining):
    source = (
        "Use IftBJoining's stable two-part assembly and 1/(U T) "
        "encounter constant. First input is IFT88, second is the "
        "remaining B1 complement. No synthesis during this pulse."
    )


ift88 = cell.stock(cytosol, "available_ift88", U)
complement = cell.stock(cytosol, "ift_b1_complement_without_ift88", U)
parts: tuple[Component, ...] = (B1Completion(b1=ift88, b2=complement, ready=b1),)
start: dict[Stock, Quantity] = {ift88: 0 * U, complement: 0 * U}
