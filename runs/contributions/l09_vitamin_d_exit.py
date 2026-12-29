"""25(OH)D leaves the lysosome before the mitochondrion hydroxylates it.

R-HSA-209766 (Reactome release 99, Vitamin D metabolism): 25(OH)D
translocates from the lysosomal lumen to the cytosol, citing PMID 26865365.
It is a black box event, so no carrier is named.

l09_cubam_gc brings the GC-calcidiol complex into the lysosome and
l10b_lgmn_gc has legumain free the steroid there, then matrix CYP27B1 take
it straight from the lumenal pool, which reads one stock across two
membranes. Put the missing step in between: the freed lumenal steroid
crosses into a cytosolic pool, and that pool is what the hydroxylase in
l10b_lgmn_gc now takes, so the lumen and the cytosol move in opposite
directions and calcitriol follows the transfer.

So the lysosomal and the mitochondrial steps are no longer in contact
through one pool, and anything that slows the exit now limits calcitriol
and the VDR route of l05_vdr. Nothing arrives until a GC-calcidiol complex
is delivered, so the default cell is unchanged.

No carrier, direction of gradient or energy coupling is given by the event,
so this is a first-order transfer and the reverse flux is left out: the
hydroxylation downstream is irreversible, which keeps the sign. Implemented,
not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10b_lgmn_gc import cytosolic, steroid


class SteroidExit(Component):
    source = (
        "R-HSA-209766, direction only. No carrier or rate is named, so "
        "assume a first-order exit over 1 T, the transit scale this cell "
        "uses for lysosomal release, and no return. A lipophilic steroid "
        "crossing a membrane needs no transporter, but whether a binding "
        "protein carries it here is unresolved."
    )
    lumen: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    exit_lumen = flow(source=lumen, target=cytosolic, rate=transfer * lumen, publish_total=True)


# Both stocks are declared, started and policed in l10b_lgmn_gc, which owns
# this route; only the transfer between them is added here.
parts: tuple[Component, ...] = (
    SteroidExit(lumen=steroid, cytosolic=cytosolic).named("l09_calcidiol_lysosomal_exit"),
)
# One steroid per unit, conserved across the lumen, the cytosol and the
# calcitriol that CYP27B1 makes from it.
start: dict[Stock, Quantity] = {}
