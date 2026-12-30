'Human Complex Portal CPX-23349, complex-9606.tsv line 1679. GBA1-SCARB2, lysosomal trafficking complex. GBA1 P04062 x1, SCARB2 Q14108 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 40159502, 18022370.'

# New ER-competent GBA1 and SCARB2 form a transport pair. PMIDs 18022370 and 40159502 support
# SCARB2-mediated delivery of GBA1 to lysosomes. Index the ER and transport cohorts in cytosol
# as in l11_copii. SCARB2 leaves the ER with its client.
# One pair uses a COPII slot until uncoating. An effective post-Golgi delay covers transport to
# an acidic lysosome, dissociation and productive membrane recruitment. Route one GBA1 to the
# existing lipid hydrolysis pool and one SCARB2 to lysosomal membrane turnover. The background
# preassembled GBA1 supply and its sole mature loss stay in l09_gba1.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for GBA1, SCARB2.
# Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_gba1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-23349, complex-9606.tsv line 1679. GBA1-SCARB2, lysosomal trafficking complex. GBA1 P04062 x1, SCARB2 Q14108 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 40159502, 18022370. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class LysosomeArrival(Component):
    source = 'One pair uses a COPII slot until uncoating. An effective post-Golgi delay covers transport to an acidic lysosome, dissociation and productive membrane recruitment. Route one GBA1 to the existing lipid hydrolysis pool and one SCARB2 to lysosomal membrane turnover. The background preassembled GBA1 supply and its sole mature loss stay in l09_gba1.'
    cargo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    delivery = parameter(0.08 / T, nonnegative=True)
    arrival = cycle(rate=delivery * cargo,
                    per_cycle=[spend(1, cargo), form(1, active), form(1, receptor)],
                    publish_extent=True)


gba1 = cell.stock(cytosol, "er_gba1", U)
scarb2 = cell.stock(cytosol, "er_scarb2", U)
complete = cell.stock(cytosol, "cpx_23349_complete", U)
loaded = cell.stock(cytosol, "cpx_23349_loaded", U)
outbound = cell.stock(cytosol, "cpx_23349_outbound", U)
golgi = cell.stock(cytosol, "cpx_23349_golgi", U)
delivered = cell.stock(lysosome, "cpx_23349_lysosomal_scarb2", U)
parts: tuple[Component, ...] = (
    Access(pool=gba1).named("cpx_23349_gba1_access"),
    synthesis(gba1, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(gba1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=scarb2).named("cpx_23349_scarb2_access"),
    synthesis(scarb2, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(scarb2, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=complete).named("cpx_23349_complete_access"),
    Contact(left=gba1, right=scarb2, joined=complete).named("cpx_23349_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi, capture=0.3 / (U * T)).named("cpx_23349_coat"),
    LysosomeArrival(cargo=golgi, active=active, receptor=delivered).named("cpx_23349_arrival"),
    degradation(delivered, 0.05 / T, source="Borrow the 20 T mature GBA1 lifetime for SCARB2."),
)
start: dict[Stock, Quantity] = {
    gba1: 0.5 * U,
    scarb2: 0.5 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    delivered: 0 * U,
}
