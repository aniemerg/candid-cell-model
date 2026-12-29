"""At equal IQGAP2 input vary CDC42 competition and compare the
Rac-dependent contribution to Arp2/3 engagement. Keep total scaffold
and bound GTP as in l01_iqgap2. Each event moves one Arp2/3 from
free to engaged. Existing branch growth draws monomers separately.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cdgap import Cdc42BranchRecruitment, arp, filament
from runs.contributions.l01_iqgap2 import r


class PlateletScaffold(Cdc42BranchRecruitment):
    source = (
        "PMID 12515716, human platelets: thrombin-responsive IQGAP2 "
        "association with Arp2/3 and actin depends on Rac1-GTP. Select "
        "only the Rac1-bound form. Assume rapid scaffold reuse and "
        "permissive nucleation factors. Set capture to 1/(U² T) in "
        "that state, borrowing l01_cdgap encounter kinetics. Leave "
        "the contribution absent outside this platelet context."
    )


route = PlateletScaffold(signal=r, sides=filament, mobile=arp.free, bound=arp.bound,
                         capture=0 / (U * U * T))
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
