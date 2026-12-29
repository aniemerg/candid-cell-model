"""R-HSA-2076383, HS3ST1 sulfates the glucosamine 3-position of heparan
sulfate. l02_hs6st2 and l02_hs6st3 build the 2-O and 6-O sulfated site
and the latter says what comes next in its own comment: later HS3ST
access. Nothing consumed that doubly sulfated site, so the chain stopped
one sulfate short of the motif that matters most.

What limits the step: the doubly sulfated sites, and with them
everything upstream of them, the GLCE epimerisation added in l06_glce,
HS2ST1 and the 6-O sulfotransferases; the Golgi PAPS that every
sulfotransferase of this cell shares, which SLC35B3 brings in against
the PAP it carries out; and the enzyme itself, supplied here. How the
product is used next: 3-O sulfation completes the antithrombin-binding
pentasaccharide, so this is the step that turns a heparan chain into an
anticoagulant one. This cell has no antithrombin, so the product
accumulates; that is a gap rather than a zero. Each transfer leaves one
PAP, which the antiport returns for fresh PAPS or IMPAD1 clears
(l06_impad1), so 3-O sulfation competes with the other transferases for
the same exchange.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l02_hs6st2 import product as double
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class ThreeOTransfer(Sulfation):
    source = (
        "R-HSA-2076383 with PMID 9346953 as its reference, as recalled "
        "and not re-read here: human 3-OST-1 transfers sulfate to the "
        "glucosamine 3-position of an already N- and 6-O-sulfated "
        "heparan sequence and is the rate-limiting step of "
        "anticoagulant heparan synthesis. No rate is reported. "
        "Borrowed: the 1/T low-occupancy transfer at unit enzyme and "
        "donor that l02_gal3st1, l05_hs2st1 and the 6-O "
        "sulfotransferases all use, so the Golgi transferases of this "
        "cell share one scale. Assumed: only the doubly sulfated site "
        "is eligible, one sulfate per site, the enzyme retained, "
        "donor inhibition and polymer length left out as there."
    )


# Owned here: the active enzyme and the 3-O-sulfated site. The doubly
# sulfated acceptor keeps its owner (l02_hs6st2), and Golgi PAPS and PAP
# keep l02_gal3st1 with the policies there, including the PAP policy
# added with l06_impad1.
active = golgi_stock("active_hs3st1")
product = golgi_stock("idoa2s_glcns3s6s")
parts: tuple[Component, ...] = (
    ThreeOTransfer(active=active, donor=paps, spent=pap, acceptor=double,
                   product=product).named("l06_hs3st1_three_o_transfer"),
    Access(pool=active).named("l06_hs3st1_active_access"),
    synthesis(active, 0 * U / T, source="Express only for a selected Golgi pulse, as for HS6ST3."),
    degradation(active, 0.05 / T, source="Borrow the 20 T HS6ST2 residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
