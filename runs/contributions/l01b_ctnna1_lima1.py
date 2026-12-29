"""UPB-P35221-Q9UHB6. EPLIN links the cadherin-catenin complex to actin.

PMID 18093941 (Abe and Takeichi 2008, PNAS; epithelial cells, binding
assays and knockdown): EPLIN (LIMA1) binds alpha-catenin within the
cadherin, beta-catenin and alpha-catenin complex and binds F-actin at
the same time, so it couples the complex to filaments. Without EPLIN
the circumferential actin belt becomes disorganized while the
cadherin complex still forms. No affinity or residence was measured.

EPLIN already attached to filament by both actin contacts (l01_lima1
bridge) captures one junctional complex that holds alpha-catenin
(l01_cdh1_actin docked). This is a second, tension-independent actin
attachment next to the direct weak and strong alpha-catenin bonds of
l01_cdh1_actin. While linked, the complex is out of the docked pool
that alpha-catenin release, direct filament encounter and the other
docked-state partners draw on, and the EPLIN bridge cannot let go of
its two actin units or serve paxillin adhesions (l01_eplin_pxn). So
EPLIN supply raises actin-coupled cadherin without tension and holds
filament units at the junction, the reported belt stabilization.

Assumed: one complex per filament-bound EPLIN, mobile and singly
attached EPLIN do not capture, and a linked complex does not advance
to the strong state or recruit vinculin. Hepatocyte CTNNA1 near
1140000 copies per cell (PMID 35579278) and half-lives near 23 h for
CTNNA1 and 56 to 61 h for LIMA1 (PMID 29449567) are whole-cell values
and set no local amount or residence. Count the linked state once
toward EPLIN, CDH1, CTNNB1 and CTNNA1, with two ACTB units.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdh1_actin import docked
from runs.contributions.l01_lima1 import bridge
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EplinCadherinLink(TransContact):
    source = (
        "PMID 18093941 contact. Rates assumed: the 1/(U T) encounter "
        "at unit partners and 2 T residence that l01_lima1 uses for "
        "each EPLIN actin contact. Both partners return on release."
    )


linked = cell.stock(cytosol, "cdh1_catenins_eplin_actin", U)
parts: tuple[Component, ...] = (
    EplinCadherinLink(receptor=bridge, sites=docked,
                      occupied=linked).named("l01b_ctnna1_lima1_link"),
)
# Compare actin-coupled cadherin (weak + strong + linked) and exposed
# filament across EPLIN supply with strengthening set to zero and on.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {linked: 0 * U}
