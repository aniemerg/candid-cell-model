"""Q03052, PMID 19922439. Schwann cell enhancer assays support
Sox10 and Oct6 synergy at Krox20. Transfer to a conditional human
EGR2 enhancer weight, 0.001 U as for MPZ. Approximate multiple
Sox sites by one limiting contact. Assume SOX10 binds first and
returns on dissociation. Resolve only the induced increment.
Borrow MPZ capture 1/(U T), 2 T residence and rapid RNA export.
Pool new EGR2 nuclear entry with protein completion.

At matched SOX10 vary Oct6 for MPZ engagement and subsequent
SEC61 demand. Include SOX10 on both loci and Oct6 on the dual
EGR2 site. Leave the alternative HOXB3 input absent for this
Schwann context. No commitment to a developmental transition.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_mpz as mpz
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


oct6, site, primed, active = (cell.stock(nucleus, name, U) for name in (
    "available_pou3f1", "egr2_mse", "egr2_mse_sox10", "egr2_mse_sox10_oct6",
))
message, inactive, busy = (cell.stock(cytosol, "egr2_" + key, U)
                           for key in ("mrna", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    mpz.MpzSite(free=mpz.free, vacant=site, bound=primed, opened=mpz.ac.opened,
                closed=mpz.ac.closed).named("egr2_sox10"),
    Access(pool=primed).named("egr2_sox10_access"),
    # Available POU3F1 is drawn by the enhancer pairing below and by
    # the loss that came with its SOX10-driven source in
    # l07_pou3f1_sox10, so its one policy sits here with the owner.
    Access(pool=oct6).named("available_pou3f1_access"),
    mpz.MpzEnhancer(first=primed, second=oct6, pair=active).named("egr2_oct6"),
    mpz.MNTTemplate(productive=mpz.ac.productive, actb=mpz.tx.actb_available, aldh2=mpz.tx.aldh2_available,
                    available=active, message=message).named("egr2_tx"),
    mpz.tr.MessageDecay(message=message, inactive=inactive).named("egr2_decay"),
    mpz.tr.Translation(message=message, free=mpz.tr.free, engaged=busy, product=mpz.egr2).named("egr2_translation"),
    degradation(mpz.egr2, 0.1 / T, source="Borrow the free SOX10 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (oct6, site, primed, active, message, inactive, busy)}
