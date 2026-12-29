"""SPOPL pairs with SPOP and makes a slower ligase out of it.

Q6IQ16, UniProt 2026_04 with PMID 22632832: SPOPL is a BTB-CUL3-RBX1
substrate adaptor that works with relatively low efficiency, complexes
holding homodimeric SPOPL or the SPOP-SPOPL heterodimer are less efficient
than those holding SPOP alone, and SPOPL may act to down-regulate the
SPOP-containing complexes. The entry puts it in the nucleus, records the
homodimer, the heterodimer with SPOP and contacts with CUL3 and MACROH2A1,
and the GO rows give ubiquitin ligase binding and CRL3 membership.

l09_spop assembles CRL3-SPOP from the nuclear CUL3-RBX1 core and the SPOP
sets, and tags DAXX with it; l09_spopl keeps a separate endosomal SPOPL
cohort for EPS15. The down-regulating arm was missing. Add a nuclear SPOPL
cohort that takes one SPOP set into a heterodimer, that heterodimer joining
the same core into a ligase which tags the same DAXX client at a third of
the rate.

So SPOPL now competes for the SPOP sets and for the nuclear core, and a
SPOPL pulse lowers the fast route while adding a slow one, which is the
down-regulation the entry describes. The cohort starts at zero, so the
default cell is unchanged.

The homodimeric SPOPL complex of the entry is left to l09_spopl, which keeps
its own adaptor pool, and MACROH2A1 is not read. Compare tagged DAXX across
SPOPL inputs at equal core and set supply. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter
from runs.contributions.l09_spop import (
    Assembly, Tagging, adaptor, client, core_n, nuclear_donor, tagged,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HeterodimerFormation(InhibitorBinding):
    source = (
        "UniProt Q6IQ16 SUBUNIT for the heterodimer. No affinity or rate is "
        "reported. Borrow the 1/(U T) capture and 2 T residence this cell "
        "uses for such contacts. One SPOPL per SPOP set, with the BTB "
        "dimer geometry left in that one unit."
    )


class SlowTagging(Tagging):
    source = (
        "UniProt Q6IQ16 FUNCTION: complexes with the heterodimer are less "
        "efficient than those with SPOP alone, with no number given. Assume "
        "a third of the l09_spop transfer coefficient, so the arm is clearly "
        "slower without being switched off, which is unknown rather than "
        "zero. One precharged nuclear package per commitment, as there."
    )
    transfer = parameter((1 / 3) / (U * U * T), nonnegative=True)


spopl = cell.stock(nucleus, "available_nuclear_spopl", U)
pair = cell.stock(nucleus, "spop_spopl_sets", U)
ligase = cell.stock(nucleus, "crl3_spop_spopl", U)
# The SPOP sets, the nuclear core, the packages, the DAXX client and its
# tagged form keep their declarations, starting amounts, policies and
# downstream delivery in l09_spop.
parts: tuple[Component, ...] = (
    HeterodimerFormation(inhibitor=spopl, partner=adaptor, bound=pair).named("l09_spop_spopl_pair"),
    Assembly(core=core_n, adaptor=pair, active=ligase).named("l09_assemble_spop_spopl"),
    SlowTagging(ligase=ligase, donor=nuclear_donor, client=client,
                tagged=tagged).named("l09_spop_spopl_tags_daxx"),
    Access(pool=spopl).named("l09_nuclear_spopl_access"),
    Access(pool=pair).named("l09_spop_spopl_sets_access"),
    synthesis(spopl, 0 * U / T, source="Optional nuclear SPOPL cohort."),
    degradation(spopl, 0.1 / T, source="Borrow the 10 T free adaptor lifetime of this cell."),
    degradation(ligase, 0.1 / T, source="Match the assembled CRL3-SPOP lifetime in l09_spop."),
)
# Each heterodimer counts one SPOPL and one SPOP set, and each assembled
# ligase adds one nuclear CUL3-RBX1 core.
start: dict[Stock, Quantity] = {spopl: 0 * U, pair: 0 * U, ligase: 0 * U}
