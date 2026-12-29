"""Optional TPPP/p25 bundling in the HDAC6 inhibition pulse.

O94811, PMID 17105200 supports a p25 bundling function shared with
p20. PMID 12093283 supports substoichiometric tubulin interaction in
vitro. Use adjacent polymer footprints without creating new lattice.
One bridge holds one accessible p25 equivalent and two polymer dimers,
independent of the p20 route. Oligomer stoichiometry is unresolved.

At fixed p25 compare HDAC6 access and GTP hydrolysis across polymer
inputs. Assume engaged p25 cannot inhibit HDAC6 or hydrolyze GTP,
consistent with the free-only activity scenario in l12_tppp. Include
two dimers in polymer balances until release with nucleotide unchanged.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tppp3 import PairCapture, polymer
from runs.contributions.l12_tppp import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P25Bundle(PairCapture):
    source = (
        "Borrow p20 effective 1/(U² T) capture and 2 T residence. "
        "Assume occupied footprints are protected from shortening."
    )


bridge = cell.stock(cytosol, "p25_tppp_polymer_pair", U)
parts: tuple[Component, ...] = (P25Bundle(binder=free, available=polymer, paired=bridge),)
start: dict[Stock, Quantity] = {bridge: 0 * U}
