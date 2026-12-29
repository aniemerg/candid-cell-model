"""Compete for first modification of glucosamine after HS2ST1.

Q9Y661 RHEA:15461, PMID 34351732 supports IdoA2S-GlcNS-IdoA2S as
an acceptor. Select nonoverlapping contexts whose distal IdoA2S is
already present and outside the counted site. The proximal iduronate
comes from HS2ST1. Count one glucosamine choice per marked site.
Stop at first O-sulfation of this glucosamine, without implying that
later additional sulfation is impossible.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_hs2st1 import modified_hs
from runs.protein_turnover import degradation, synthesis


class HeparanSiteAccess(Component):
    source = "Allow simultaneous HS3ST4 and HS6ST2 unit demands on the eligible pulse."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class HeparanThreeTransfer(Sulfation):
    source = (
        "Borrow HS6ST2 unit-input 1/T for equal access without assuming "
        "measured selectivity. One PAPS to PAP per 3-O sulfate. "
        "Golgi luminal reaction with buffered protons."
    )


active = golgi_stock("active_hs3st4")
product = golgi_stock("idoa2s_glcns3s")
parts: tuple[Component, ...] = (
    HeparanSiteAccess(available=modified_hs),
    HeparanThreeTransfer(active=active, donor=paps, spent=pap, acceptor=modified_hs, product=product),
    synthesis(active, 0 * U / T, source="Supply only in a matched acceptor context."),
    degradation(active, 0.05 / T, source="Borrow HS6ST2 20 T lifetime."),
)
# At equal eligible heparan input and HS6ST2 compare 6-O product
# with and without the HS3ST4 pulse. Count two PAPS per branch
# endpoint from unsulfated proximal iduronate, one for modified_hs.
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
