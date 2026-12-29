"""Follow the second B3GNT5 acceptor after the existing LacCer transfer.

Compare nLc5Cer and LFNG donor availability with and without Golgi
B4GALT3/4 activity. Add nLc5Cer to the shared lipid backbone total.
Each extension consumes one UDP-GlcNAc and releases one UDP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_b4galt3 as lipids
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen


class ParaglobosideExtension(lipids.LipidTransfer):
    source = (
        "Q9BYG0 PMID 11283017 recombinant beta3Gn-T5 accepted "
        "neolactotetraosylceramide as well as LacCer. Assume both "
        "acceptors dilute, independent of each other and accessible "
        "to one Golgi enzyme. Borrow the existing 1/T unit-input "
        "LacCer transfer scale. Buffer protons and metal."
    )


# The original loop retains this enzyme in start without an individual alias.
active = next(s for s in lipids.start if s.key.endswith(".golgi_active_b3gnt5"))
product = golgi_stock("nlc5cer")
route = ParaglobosideExtension(active=active, site=lipids.nlc4, donor=lumen,
                              product=product, released=udp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {product: 0 * U}
