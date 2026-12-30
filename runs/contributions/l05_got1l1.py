"""Q8NHS2 RHEA:21824. PMID 25287256 concerns a proposed
racemase role. Select the annotated L-aspartate transamination
only. Assume cytosolic PLP-loaded human sites where expressed,
without inferring tissue abundance. Apply the same equilibrium
as GOT1 because both share substrates and compartment.

At matched GOT1 and ACLY supply vary GOT1L1 and compare OAA
available to MDH1 and aspartate to CAD. Each net transfer preserves
Asp + OAA, Glu + AKG and the total number of amino groups.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_got1 import CytosolicAspartateTransfer, asp, keto, glutamate, oaa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GotLikeTransfer(CytosolicAspartateTransfer):
    source = (
        "Q8NHS2. Borrow GOT1 unit-site turnover and apparent equilibrium "
        "0.147 at pH 7 and 311.15 K from the NIST model in l10_got1."
    )


active = cell.stock(cytosol, "active_got1l1_sites", U)
# GOT1L1 forms a 2-chain enzyme. Mature GOT1L1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
got1l1_assembly = homomer(
    "GOT1L1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q8NHS2 (GOT1L1), RHEA:21824, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    GotLikeTransfer(enzyme=active, aspartate=asp, akg=keto, glutamate=glutamate, oaa=oaa),
    synthesis(got1l1_assembly.chain, 0 * U / T, source="Conditional GOT1L1 supply."),
    degradation(active, 0.05 / T, source="Borrow GOT1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *got1l1_assembly.parts)
start.update(got1l1_assembly.start)
