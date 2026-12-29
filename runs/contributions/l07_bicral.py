"""Alternative BICRAL commitment in the existing GBAF supply.

Q6AI39 PMID 29374058 supports mutually exclusive GLTSCR1 and
GLTSCR1L assemblies. R-HSA-9932443. Use the same SMARCC1 pair,
SMARCD1, BRD9 and SMARCA4 motor as the BICRA route. Assume identical
capture order and activity. Pool complete units only after irreversible
motor capture. Existing intact loss removes the committed subunits.
Subsequent motor exchange does not release either free paralog.

At matched total paralog supply compare BICRA alone to an equal
split, then vary BICRAL alone at limiting BRD9. Follow assembled GBAF,
ATP-dependent opening and SMARCE1 access to the C1-C1-D1 trimer.
Expect symmetry only without BICRA-specific sinks such as BRM. Each
commitment retains one paralog, one BRD9, two C1, one D1 and a motor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l07_ncbaf as n
from runs.nuclear_inventory import cell, nucleus


bicral, paired, core = (
    cell.stock(nucleus, key, U) for key in
    ("free_bicral", "smarcc1_homodimer_smarcd1_bicral", "ncbaf_bicral_brd9_core")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bicral, paired, core)}
parts: tuple[Component, ...] = (
    pt.synthesis(bicral, 0 * U / T, source="Optional nuclear BICRAL input."),
    pt.degradation(bicral, 0.05 / T, source="Match free BICRA 20 T lifetime."),
    n.NcBafStep(scaffold=n.trimer, partner=bicral, assembled=paired).named("bicral_trimer"),
    n.NcBafStep(scaffold=paired, partner=n.brd9, assembled=core).named("bicral_brd9"),
    n.NcBafStep(scaffold=core, partner=n.motor, assembled=n.gbaf, release=0 / T).named("bicral_motor"),
    *(n.RemodelerAccess(pool=s).named(f"bicral_access_{i}") for i, s in enumerate((bicral, paired, core))),
)
