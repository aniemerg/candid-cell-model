"""NEDD4 tags the released ERBB4 s80 fragment, which the nucleus never sees.

R-HSA-1977296 (Reactome release 99, Downregulation of ERBB4 signaling):
NEDD4 ubiquitinates the ERBB4 JM-a CYT-1 s80 dimer, citing PMID 19193720
(Zeng et al. 2009), where NEDD4 binds the intracellular fragment through
its PY motif, ubiquitinates it and lowers its amount and its signalling.

l07_erbb4_s80_esr1 releases the s80 fragment from the membrane stub and
sends it to the nucleus to pair with ESR1 at the ERBB4 promoter, with a
plain first-order loss beside that. l09_erbb4_tag has WWP1 and ITCH tag the
surface receptor, a different molecular form. Add the fragment's own ligase:
a NEDD4 cohort takes one charged UBE2D package of l09_uba1 onto the
cytosolic fragment and the shared proteasome of l09_turnover digests it.

So the fragment is now a proteasome client, the tagging competes with the
nuclear route and with the first-order loss for the same pool, and less s80
reaches the ESR1 pairing and the promoter it occupies. NEDD4 starts at zero,
so the default cell is unchanged and that loss stands for the rest.

Reactome names a dimer of the fragment; this module counts one fragment per
event, since the cell holds no dimer state, so the stoichiometry is left
unresolved rather than asserted. The PY-motif contact is not a separate
state here. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_erbb4_s80_esr1 import s80
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FragmentTagging(Component):
    source = (
        "R-HSA-1977296 with PMID 19193720 for the ligase, the substrate and "
        "the direction. No rate is reported. Borrow the 1/(U² T) transfer "
        "that l09_erbb4_tag assumes for the surface receptor, with one "
        "charged package standing for the chain and the ligase retained, "
        "which lumps the HECT thioester step that file resolves."
    )
    ligase: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * fragment * donor,
                per_cycle=[move(1, fragment, tagged), move(1, donor, discharged)],
                publish_extent=True)


ligase, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_nedd4", "ub_erbb4_s80", "proteasome_erbb4_s80",
        "erbb4_s80_peptide_equivalents",
    )
)
# The fragment, the charged donor, the discharged E2 and the proteasome keep
# their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    FragmentTagging(ligase=ligase, fragment=s80, donor=charged, discharged=e2,
                    tagged=tagged).named("l09_nedd4_tags_erbb4_s80"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_erbb4_s80"),
    Process(bound=busy, free=free, products=products).named("l09_process_erbb4_s80"),
    *(Access(pool=s).named("l09_" + label + "_access")
      for s, label in ((ligase, "available_nedd4"), (tagged, "ub_erbb4_s80"))),
    synthesis(ligase, 0 * U / T, source="Optional cytosolic NEDD4 cohort."),
    degradation(ligase, 0.1 / T, source="Borrow the 10 T free ligase lifetime of this cell."),
)
# Each tagged or proteasome-bound unit counts one s80 fragment with its
# ubiquitin package until the peptides are counted.
start: dict[Stock, Quantity] = {ligase: 0 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U}
