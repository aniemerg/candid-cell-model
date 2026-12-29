"""R-HSA-1971487. The chondroitin sulfotransferases of this cell have
no chain to work on: this is the step that makes one.

l01_chst7 sulfates the 6-O position of GalNAc on Golgi chondroitin and
says in its own first line to "supply unmodified GalNAc sites", so that
acceptor starts and stays wherever it is seeded; l05b_chst3, l12_ust and
l02_dse work on the same kind of chain. None of them has a producer.
The chondroitin polymerase is what adds the sugars, alternating GalNAc
and glucuronate onto the growing chain, and this event is the GalNAc
half of that alternation, catalysed by the CHSY1:CHPF type complex
(CHPF2 is the subunit the event names). Its references are PMID
23774590, 12907687, 21129727 and 12761225.

What limits the step: luminal UDP-GalNAc, the pool l01_galnt1 owns and
that the mucin-type O-glycosylation routes and SLC35A2-family exchange
of l08b_slc35a2_galnac share, so chondroitin elongation and O-glycan
initiation compete for one donor; the polymerase complex; and the
glucuronate-terminated chain end that the alternating transfer
provides. What the product does next: each transfer gives one
GalNAc-terminated site, which is exactly the acceptor l01_chst7
sulfates with PAPS, and from there the chain reaches the 4-O and
2-O sulfation and the epimerisation routes, and eventually the
lysosomal degradation of l02_arsb and l09_galns. One UDP is returned
to the Golgi pool that the galactosyl- and glucuronyl-transferases of
this cell also use, so elongation is priced in the same currency as
the rest of Golgi glycosylation. The proteoglycan cores the event
lists, decorin and biglycan among them, are present in this cell
(l09_dcn_mmp7, l02_ecm1) but are not resolved as chain carriers: sites
are counted, not chains, as l01_chst7 counts them.

Absorbed or unresolved: the glucuronate half of the alternation is not
here, so the glucuronate-terminated acceptor is an optional input with
no producer, which is the honest state of this arm until that sibling
reaction is added; with it the two would make a cycle and the chain
would grow. The polymerase is one complex stock, so CHSY1, CHSY3,
CHPF and CHPF2 are not resolved and no subunit is separately limiting.
The linkage tetrasaccharide and chain initiation are not modeled, nor
is chain length: a transfer adds a site, not a residue to a counted
polymer. The rate is the 1/(U² T) Golgi transfer scale that
l03_dystroglycan and l02_a4gnt use at unit inputs, with manganese and
luminal pH buffered as there; no constant is taken from the four
references. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_chst7 import sites
from runs.contributions.l01_galnt1 import donor as udp_galnac
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class ChainElongation(Component):
    source = (
        "Reactome R-HSA-1971487 with the CHSY1:CHPF type polymerase and "
        "CHPF2. One UDP-GalNAc spent and one UDP returned per site "
        "added, the enzyme retained. Borrow the 1/(U² T) Golgi transfer "
        "scale of l03_dystroglycan and l02_a4gnt at unit enzyme, donor "
        "and acceptor, linear in each in the dilute regime. Manganese "
        "and luminal pH buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=transfer * enzyme * donor * acceptor,
        per_cycle=[move(1, acceptor, product), move(1, donor, spent)],
        publish_extent=True,
    )


enzyme = golgi_stock("chondroitin_polymerase")
acceptor = golgi_stock("chondroitin_glca_end")
parts: tuple[Component, ...] = (
    ChainElongation(enzyme=enzyme, donor=udp_galnac, spent=udp, acceptor=acceptor,
                    product=sites).named("l05_chondroitin_galnac_transfer"),
    # The acceptor has this one draw. Luminal UDP-GalNAc, UDP and the
    # GalNAc-terminated sites keep their owners in l01_galnt1,
    # l03_dystroglycan and l01_chst7.
    synthesis(enzyme, 0.05 * U / T, source=(
        "Assume Golgi delivery balancing a unit complex, as l01_chst7 "
        "assumes for its sulfotransferase."
    )),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T Golgi enzyme lifetime used there."),
    synthesis(acceptor, 0 * U / T, source=(
        "Optional glucuronate-terminated chain ends. The alternating "
        "glucuronate transfer that would make them is not in this cell."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, acceptor: 0 * U}
