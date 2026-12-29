"""UPB-P63092-Q8NHY3. GAS2L2 presents inactive Gs to the A2A receptor.

PMID 23994616 (Wu et al. 2013, Biochim Biophys Acta; pull-down,
coimmunoprecipitation and FRET in cultured cells): GAS2L2 binds the
long cytoplasmic tail of the A2A adenosine receptor and the inactive
form of G alpha s, and raising GAS2L2 raises A2A-evoked cAMP in a
way that needs the receptor tail. The authors propose that it brings
the trimeric G protein next to the receptor. No affinity or rate.

l02_a2a_gas2l2 coded this for G alpha olf by transfer. This module
adds the measured partner. An adenosine-occupied A2A receptor of
l02_a2a_gas2l2 exchanges GTP onto the Gs heterotrimer of l12_adrb2.
Free GAS2L2 of l01_gas2l2 docks an inactive Gs heterotrimer, and an
occupied receptor activates a docked heterotrimer faster and returns
GAS2L2. Gs-GTP joins the pool the adenylyl cyclases read and is reset
by the existing GTPase step.

What other mechanisms see: adenosine now draws on the Gs heterotrimer
that ADRB2, ADRB1, HTR4 and the other Gs receptors share. GAS2L2 held
on Gs is unavailable for Golf, stress fiber docking and EB1 guidance.
Receptor and Gs heterotrimer supply are zero or optional by default,
so nothing changes until both are present.

Assumed: every occupied receptor is active, a docked heterotrimer is
unavailable to other receptors until released, the twofold assisted
exchange l02_a2a_gas2l2 uses for Golf, and all rates. Direct A2A to
Gs coupling was not in the cell before and is ordinary pharmacology
for this receptor, added here without a separate source. The held
state counts one GAS2L2, one Gs alpha with GDP and one beta-gamma.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gas2l2 import free as gas2l2
from runs.contributions.l02_a2a_gas2l2 import occupied
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import active, trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class A2aGsCoupling(Component):
    source = (
        "PMID 23994616. Rates assumed: direct exchange 1/(U U T) as "
        "for ADRB2 in l12_adrb2, GAS2L2 docking 1/(U T) with 2 T "
        "residence and assisted exchange 2/(U U T) as in "
        "l02_a2a_gas2l2. One GTP per activation. The occupied "
        "receptor is read and retained, and GAS2L2 is returned."
    )
    occupied: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta_gamma: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(2 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * occupied * trimer * donor,
                 per_cycle=[move(1, trimer, alpha), form(1, beta_gamma),
                            move(1, donor, displaced)], publish_extent=True)
    dock = cycle(rate=docking * scaffold * trimer,
                 per_cycle=[move(1, trimer, held), spend(1, scaffold)])
    undock = cycle(rate=undocking * held,
                   per_cycle=[move(1, held, trimer), form(1, scaffold)])
    present = cycle(rate=assisted * occupied * held * donor,
                    per_cycle=[move(1, held, alpha), form(1, scaffold), form(1, beta_gamma),
                               move(1, donor, displaced)], publish_extent=True)


held = cell.stock(cytosol, "gas2l2_gs_heterotrimer", U)
# Gs heterotrimer, free GAS2L2 and GTP keep their existing share policies.
parts: tuple[Component, ...] = (
    A2aGsCoupling(occupied=occupied, trimer=trimer, alpha=active, beta_gamma=partner,
                  scaffold=gas2l2, held=held, donor=gtp,
                  displaced=gdp).named("l01b_gnas_gas2l2_a2a_coupling"),
)
# Compare Gs-GTP and cAMP at matched adenosine and receptor across
# GAS2L2, and ADRB2-driven Gs-GTP as adenosine rises.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {held: 0 * U}
