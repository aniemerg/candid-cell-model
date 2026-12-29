"""BB versus AA capture of a common surface PDGFR alpha cohort.

CPX-1876 Description starts with an inconsistent A-chain label. Use
Identifiers P01127(2), UniProt P01127 PDGFB and the human homodimer
crystal structure PDB 1PDG (3 angstrom). One BB uses two B chains.
Only the secreted l02_pdgfa pool can bind. Retained BB is unavailable.

Compare BB secretion fractions at equal chains and follow AA capture,
PDGFRA double phosphorylation and TEK effector recruitment. Count one
dimer per capture extent in chain balances. Count two surface receptors
per activated dimer through all l12_pdgfra states. Neglect dissociation
and internalization during this short high-affinity pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l02_pdgfa as ligand, l12_pdgfra as receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaCapture(Component):
    source = (
        "PMID 7679113 recombinant human receptor ectodomain binding, "
        "AA and BB bind alpha at 0.5-1 nM and ligand is bivalent. Use "
        "equal synthetic capture constants and a lumped second encounter. "
        "Assume two alpha monomers per activation and no beta receptors. "
        "Track homodimers only, leaving AB outside this comparison."
    )
    dimer: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=capture * available * available * dimer,
        per_cycle=[spend(1, dimer), spend(2, available), form(1, active)], publish_extent=True,
    )


class SignalAccess(Component):
    source = (
        "Assume proportional receptor access and competition between "
        "PDGFRA and TEK for the same p85-p110 pool on their docking timescale."
    )
    available: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    receptors = share(available, capacity=limit * available, grant=proportional)
    effectors = share(kinase, capacity=limit * kinase, grant=proportional)


available = cell.stock(cytosol, "surface_pdgfra_monomers", U)
aa = AlphaCapture(dimer=ligand.routes["aa"][-1], available=available,
                  active=receptor.unmarked).named("pdgf_aa_capture")
bb = AlphaCapture(dimer=ligand.routes["bb"][-1], available=available,
                  active=receptor.unmarked).named("pdgf_bb_capture")
parts: tuple[Component, ...] = (aa, bb, SignalAccess(available=available, kinase=receptor.free))
# Supply surface monomers explicitly, separate from preactivated dimers.
start: dict[Stock, Quantity] = {available: 0 * U}
