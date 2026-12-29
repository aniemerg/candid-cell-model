"""R-HSA-1604359. Compare soluble MMP2 arrival with a fixed proenzyme
pulse and matched active MMP1 or MMP7. Each held form counts one
precursor and one activator. Intact removed prodomains account for
MMP7 products separately from the two pieces in the MMP1 branch.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_mmp7 import active as seven
from runs.contributions.l02_mmp1 import active as one
from runs.contributions.l02_mmp15 import active, first, intermediate, precursor
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleProcessing(MatrixProcessing):
    source = (
        "PMID 7981201 reports an intermediate awaiting autocleavage "
        "after collagenase. Use the shared soluble MMP2 intermediate. "
        "PMID 8194591 reports complete prodomain removal without "
        "autolysis by matrilysin. Assume pericellular access, 1/(U T) "
        "capture and 2 T processing as for MMP3 on MMP9. Buffer water "
        "and metals. Published endpoints do not set rates in T."
    )


by_one, by_seven, domain = states = tuple(
    cell.stock(cytosol, "soluble_prommp2_" + label, U)
    for label in ("on_mmp1", "on_mmp7", "released_prodomain")
)
parts: tuple[Component, ...] = (
    SolubleProcessing(enzyme=one, precursor=precursor, held=by_one, mature=intermediate,
                      peptide=first, turnover=0.5 / T).named("mmp1_initiates_mmp2"),
    SolubleProcessing(enzyme=seven, precursor=precursor, held=by_seven, mature=active,
                      peptide=domain, turnover=0.5 / T).named("mmp7_matures_mmp2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
