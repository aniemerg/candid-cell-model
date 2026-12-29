"""Human-GEM 2.2.0 MAR00901 (CC BY 4.0). G00083 counts one
extended nLc6 backbone bearing the B determinant. Compare type I B
supply and UDP-Gal depletion across nLc5Cer inputs. Two UDP
and one GDP return per complete extension from nLc5Cer.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_b4galt3 import LipidTransfer, b4galt4
from runs.contributions.l06_abo_b import active, gal, gdp, golgi_stock, lumen, udp
from runs.contributions.l11_b3gnt5 import product as nlc5
from runs.protein_turnover import degradation, synthesis


class TypeTwoLipid(LipidTransfer):
    source = (
        "NBK579929 type 2 H modification by FUT1 and terminal "
        "B galactosylation. Assume the terminal GlcNAc of nLc5Cer "
        "is accessible to the same B4GALT4 as Lc3Cer (PMID 9792633), "
        "without assigning exclusive specificity. Borrow 1/(U² T) "
        "dilute Golgi transfer for each exposed terminus, buffering "
        "protons and metals."
    )


nlc6 = golgi_stock("nlc6cer")
fut1 = golgi_stock("active_fut1")
h = golgi_stock("vi2_fuc_nlc6cer")
b = golgi_stock("g00083")
parts: tuple[Component, ...] = (
    TypeTwoLipid(active=b4galt4, site=nlc5, donor=gal, product=nlc6, released=udp).named("nlc6cer"),
    TypeTwoLipid(active=fut1, site=nlc6, donor=lumen, product=h, released=gdp).named("fut1_nlc6"),
    TypeTwoLipid(active=active, site=h, donor=gal, product=b, released=udp).named("abo_b_nlc6"),
    synthesis(fut1, 0 * U / T, source="Optional Golgi FUT1 input."),
    degradation(fut1, 0.05 / T, source="Match illustrative B transferase residence of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nlc6, fut1, h, b)}
