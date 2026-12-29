"""P78562 PMID 18597632. Mouse osteoblast work supports binding
of triphosphorylated MEPE-ASARM to hydroxyapatite and PHEX cleavage.
Langmuir 40 (2024) 1747 models osteocalcin binding to apatite facets.
Test a limited shared surface area in a bone cohort. Mutual exclusion
is an assumption, without inferring identical chemical contacts or
mineral growth. Compare mature osteocalcin left for SPP1 binding.
Each occupied site holds one peptide or Gla-osteocalcin. Retain all
three phosphates in the fragment equivalent after proteolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l11_bglap import secreted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePeptidase(Component):
    source = (
        "Assume one productive encounter removes free intact peptide "
        "at 1/(U T). Buffer water and use mature zinc-loaded surface "
        "enzyme. Bound substrate must dissociate before cleavage."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pieces: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = flow(source=substrate, target=pieces, rate=activity * active * substrate, publish_total=True)


class MineralContact(ProteoglycanRetention):
    source = "Borrow biglycan contact 1/(U T) and 4 T residence for both ligands."


active, peptide, pieces, sites, masked, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_phex", "mepe_asarm_3p", "asarm_3p_fragments", "apatite_sites", "apatite_asarm", "apatite_bglap",
))
parts: tuple[Component, ...] = (
    SurfacePeptidase(active=active, substrate=peptide, pieces=pieces),
    MineralContact(core=peptide, partner=sites, bound=masked).named("asarm_adsorption"),
    MineralContact(core=secreted, partner=sites, bound=occupied).named("bglap_adsorption"),
    Access(pool=peptide).named("asarm_access"),
    Access(pool=sites).named("apatite_access"),
    synthesis(active, 0 * U / T, source="Optional osteoblast surface delivery."),
    degradation(active, 0.05 / T, source="Borrow 20 T matrix enzyme lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
