"""O60755. The step from galanin-bound GALR3 to an open GIRK channel.

The signed GAL to GALR3 edge rests on three records, and one of them
carries the physiological step: PMID 9722565 (Smith et al., J Biol Chem
1998;273:23321-23326, cloned human and rat GALR3 expressed in Xenopus
oocytes) shows that galanin at GALR3 activates G-protein-coupled
inwardly rectifying potassium channels, the readout that defined the
receptor's pertussis-toxin-sensitive Gi/Go coupling. PMID 9832121
(Kolakowski et al. 1998) and PMID 9880084 (Borowsky et al. 1998) give
the cloning and binding pharmacology that l01_galr3 already uses, and a
signed edge on its own fixes neither contact nor rate.

Why this step is missing. l01_galr3 couples galanin-bound GALR3 to the
shared Gi2 reporter of l08_gnai2, whose cycle deliberately keeps
beta-gamma occupied through activation, so no free beta-gamma is
produced and the published GIRK response has no path in this cell. The
specific consumer this module supplies is l05_girk, whose atrial
GIRK1:GIRK4 channel opens in proportion to accessible_g_beta_gamma, the
pool released by the Go cycle of l11_gnao1. So the step added here is
galanin-bound-GALR3-catalysed nucleotide exchange on the Go
heterotrimer, which frees one beta-gamma per exchange.

What changes downstream. More accessible beta-gamma opens more
GIRK1:GIRK4, which moves intracellular potassium of l10_nak to the bath,
the same two pools the sodium-potassium pump works against; the GIRK2
and GIRK3 channels and the other beta-gamma readers (l12_plekhg2,
l05_glp1r, l05_cgrp, l08_asip among them) see the same rise. Each
exchange also spends one GTP for one GDP from the shared nucleotide
pools, and the Go heterotrimer it consumes is no longer available to the
background receptor drive in l11_gnao1. The galanin-GALR3 complex is
read, not consumed, so the receptor is retained and keeps catalysing,
and the spexin branch of l01_galr3 is untouched.

Measured in the source: the GIRK response to galanin at GALR3 and its
pertussis-toxin sensitivity. Not in it: any exchange rate, the Go versus
Gi fraction, or a mapping from oocyte current to this cell's U and T.
Borrowed: the 1/(U^2 T) exchange scale is the one l01_galr3 already uses
for the GALR3 to Gi2 branch, so the two branches are comparable at equal
pools, and the cycle's bookkeeping follows the receptor-driven exchange
of l06_adrb1. Assumed: that GALR3 drives Go as well as Gi2, which is the
reading the pertussis-toxin-sensitive GIRK response supports but does
not prove, and that one beta-gamma becomes accessible per exchange, as
l11_gnao1 already assumes. The existing receptor_drive term in
l11_gnao1 stands for unspecified sustained receptor input and is left
alone; this adds the galanin-GALR3 contribution beside it rather than
replacing it, because no measurement here separates the two.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_galr3 import gal
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import active, partner, trimer
from runs.nuclear_inventory import cell


class GalR3GoExchange(Component):
    """Galanin-bound GALR3 catalysing GDP for GTP on the Go heterotrimer."""
    source = (
        "PMID 9722565, direction only: galanin at GALR3 opens GIRK, a "
        "beta-gamma readout of Gi/Go exchange. Borrow the 1/(U^2 T) "
        "exchange scale of the GALR3 to Gi2 branch in l01_galr3 and the "
        "per-cycle bookkeeping of the receptor-driven exchange in "
        "l06_adrb1. The receptor is read, not spent, so it is retained "
        "and acts repeatedly. One beta-gamma per exchange, as in "
        "l11_gnao1. No reverse reaction: hydrolysis and trimer "
        "restoration stay with their owner in l11_gnao1."
    )
    receptor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=activation * receptor * trimer * donor,
        per_cycle=[move(1, trimer, active), form(1, partner), move(1, donor, released)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    GalR3GoExchange(receptor=gal, trimer=trimer, active=active, partner=partner,
                    donor=gtp, released=gdp).named("l12_galr3_go_exchange"),
)
# No new stock is declared: every pool here already has an owner. The Go
# heterotrimer now carries one allocation policy in l11_gnao1, its owner,
# because this exchange and the background drive there both spend it.
# Compare open GIRK1:GIRK4, potassium efflux and free GTP across galanin
# input at fixed GALR3, and against the spexin branch of l01_galr3.
start: dict[Stock, Quantity] = {}
