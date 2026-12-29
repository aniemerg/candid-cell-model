"""Secreted CBLN1 hexamers take surface NRXN2-beta away from NLG1 contacts.

UPB-P23435-Q9P2S2 (UniProtKB 2026_04, P23435 SUBUNIT). CBLN1 is a
secreted homohexamer of disulfide-linked trimers that binds NRXN1 and
NRXN2 alpha and beta forms (by similarity to mouse Q9R171 and
PMID 27418511). PMID 27418511 (Elegheert 2016, structures, binding assays
and mouse cerebellum): one Cbln1 hexamer anchors GluD2 amino-terminal
dimers to one monomeric beta-neurexin, and that anchoring is needed for
D-serine-dependent GluD2 signaling in vivo. PMID 21410790 (Matsuda and
Yuzaki 2011, cultured neurons and bead assays): Cbln1 binds only
neurexins carrying the splice site 4 insert, binding is insensitive to
extracellular calcium, and Cbln1 competes with synaptogenesis by
neuroligin 1 lacking insert B, consistent with a shared NRX(S4+)
receptor. LRRTM2, which needs the insert-free form, did not compete.

Consequence modeled here, measured in direction only: a hexamer holds
one surface NRXN2-beta, so fewer receptors remain for the apposed NLG1
sites of l02_nrxn2 and for uptake in l12_sorcs1 (which already assumes
that engaged receptors are protected). Mouse NRXN1-beta observations are
borrowed for human NRXN2-beta. No affinity is transferred.

Not modeled: the trans half of the bridge. GluD2 in l08_grid2 sits on
this same membrane under an assumed permissive context, and joining it
to this cell's own neurexin would be a cis contact the sources do not
support. A partner cell is needed before anchoring can gate that route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CerebellinCapture(Component):
    source = (
        "P23435, PMID 27418511: one CBLN1 hexamer per neurexin monomer "
        "(measured stoichiometry, mouse NRXN1-beta with insert 4). "
        "PMID 21410790: insert 4 is required and calcium is not. "
        "Assumed: the l02_nrxn2 on-rate of 1/(U T), so both partners meet "
        "receptors equally, and a 10 T mean residence, five times the NLG1 "
        "contact, as an illustrative tighter bridge. Neither is a measured "
        "ratio. The rate absorbs cleft diffusion and hexamer orientation. "
        "insert is 1 when the tracked beta form carries splice insert 4 and "
        "0 when it lacks it. Intermediate values scale the encounter rate "
        "and do not create a protected insert-free subpool."
    )
    receptor: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    insert = parameter(1, within=(0, 1))
    capture = cycle(
        rate=association * insert * receptor * hexamer,
        per_cycle=[spend(1, receptor), spend(1, hexamer), form(1, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * held,
        per_cycle=[spend(1, held), form(1, receptor), form(1, hexamer)],
    )


# Hexamer equivalents in the cleft, an external input. This cell has no
# CBLN1 translation or secretion, so the amount is supplied, not made.
hexamer = cell.stock(cytosol, "extracellular_cbln1_hexamer", U)
held = cell.stock(cytosol, "nrxn2_beta_cbln1_hexamer", U)
# surface keeps its one share policy in l12_sorcs1. None is added here.
bridge = CerebellinCapture(receptor=surface, hexamer=hexamer, held=held).named(
    "l12b_cbln1_nrxn2_bridge")
parts: tuple[Component, ...] = (bridge,)
# Compare NLG1 contacts after equal NRXN2-beta delivery with or without a
# hexamer pulse. Add held to the delivered receptor balance of l02_nrxn2.
# Free plus held hexamer is fixed. No CBLN1 by default: unknown, not zero.
start: dict[Stock, Quantity] = {hexamer: 0 * U, held: 0 * U}
