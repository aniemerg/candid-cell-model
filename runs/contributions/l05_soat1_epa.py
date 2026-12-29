"""MAR03664 RHEA:46613. Select the Human-GEM SOAT1 possibility
on the cytosolic ER face. PMC2982893 supports cholesterol-dependent
activation and donor discrimination. No EPA-specific kinetics
inferred. Keep this conditional omega-3 cohort apart from matrix
DHA shortening and preserve all five cis bonds.

At matched upstream FADS1 supply vary cholesterol and compare
ELOVL2 extension and EPA reactivation. Each ester holds one sterol
and one EPA chain. Hydrolysis returns free EPA to l06_epa. The CoA
released on transfer is required again for ATP-driven ligation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_soat1_c16 import SterolStorage, active, cholesterol, coa, ces1
from runs.contributions.l02_ces1 import SterolEsterRelease
from runs.contributions.l06_epa import acid, epa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpaStorage(SterolStorage):
    source = "Assume half the oleoyl dilute coefficient as in l05_soat1_lin with common Hill activation."


class EpaReturn(SterolEsterRelease):
    source = "Extrapolate optional CES1 accessibility and 0.5/(U T) dilute hydrolysis from C18:2."


ester = cell.stock(cytosol, "er_cholesteryl_eicosapentaenoate", U)
parts: tuple[Component, ...] = (
    EpaStorage(enzyme=active, sterol=cholesterol, donor=epa, ester=ester, coa=coa, activity=1 / (U * T)),
    EpaReturn(active=ces1, substrate=ester, sterol=cholesterol, fatty=acid),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
