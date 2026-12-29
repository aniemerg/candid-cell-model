"""Q9BWV1 BOC. The limiting site is its SHH-binding ectodomain: BOC
takes surface SHH and hands it to PTCH1.

UniProt's function lead, from PMIDs 11782431, 12634428 and 20519495,
is that BOC together with CDON forms a coreceptor required for sonic
hedgehog handoff to its patched receptor. GO:0140597 protein carrier
activity is ISS and the adhesion term is IBA, so the carrier role is
inferred from sequence while the handoff itself is what the cited
work reports. R-HSA-375138 and R-HSA-5635850 are the Reactome events
for the same step.

Coded here: one surface BOC captures one dual-lipidated surface SHH
of l11_shh and then hands it to an apposed PTCH1 of l12_hhip,
producing the occupied receptor state that l01_smo_entry already
counts and returning BOC free to take another ligand. So BOC is a
catalyst for delivery, which is what a coreceptor that hands off is.

Where the cargo goes and what responds: SHH leaves the surface pool
that HHIP traps in l02_hhip_shh and that l01_smo_entry's direct
recognition draws on, so BOC competes with the inhibitor for ligand
and adds a second route to the same occupied PTCH1; more occupied
PTCH1 means more SMO reaching the cilium there, with GPR161 export
and GLI2 tip recruitment behind it. The direct route is left in
place, so BOC raises delivery rather than being required for it,
which is the honest reading of a coreceptor in a cell that already
lets ligand and receptor meet.

Not coded: CDON's half of the coreceptor. l01_cdon builds it on an
N-cadherin contact and says in so many words that it leaves BOC and
trans adhesion permissive, so pairing the two would mean deciding
how one CDON site serves both roles, which no record here settles:
unknown, not zero. Assumed: one SHH per BOC, 1/(U T) capture with 2 T
residence and a 1/(U T) handoff, the scales the neighbouring
hedgehog contacts use, and a 20 T surface lifetime. Nothing measured.
BOC is absent by default.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_smo_entry import complex_shh
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_shh import surface
from runs.contributions.l12_hhip import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LigandCapture(SkaPairing):
    source = (
        "UniProt Q9BWV1 and its cited handoff work. Assume one SHH per "
        "surface BOC with the 1/(U T) encounter and 2 T residence the "
        "other hedgehog contacts in this cell borrow. No affinity."
    )


class ReceptorHandoff(Component):
    source = (
        "The handoff itself: BOC passes the ligand to an apposed PTCH1 "
        "and comes away free. Assume 1/(U T) at unit partners, the "
        "scale l01_smo_entry uses for PTCH1 recognition, and that the "
        "receptor state formed is the one that module already counts."
    )
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hand_off = cycle(rate=transfer * loaded * receptor,
                     per_cycle=[spend(1, loaded), move(1, receptor, occupied),
                                form(1, carrier)], publish_extent=True)


boc = cell.stock(cytosol, "surface_boc", U)
loaded = cell.stock(cytosol, "boc_dual_shh", U)
parts: tuple[Component, ...] = (
    Access(pool=boc).named("l02_surface_boc_access"),
    Access(pool=loaded).named("l02_boc_shh_access"),
    LigandCapture(first=boc, second=surface, pair=loaded).named("l02_boc_shh_capture"),
    ReceptorHandoff(loaded=loaded, receptor=receptor, occupied=complex_shh,
                    carrier=boc).named("l02_boc_shh_handoff"),
    synthesis(boc, 0 * U / T, source="Conditional surface BOC cohort. Assumed."),
    degradation(boc, 0.05 / T, source="Assume a 20 T surface lifetime. Not measured."),
)
# Loaded counts one BOC and one SHH with its cholesterol and palmitoyl
# groups; the handoff leaves the SHH on PTCH1 and the BOC free. Vary
# BOC at matched HHIP and compare occupied PTCH1 and ciliary SMO.
start: dict[Stock, Quantity] = {boc: 0 * U, loaded: 0 * U}
