"""Q68CZ2 with P56945. PMID 15140944, MDA-MB-468 cells: tensin-3
forms a complex with FAK and p130Cas. EGF lowers FAK and Cas
tyrosine phosphorylation, the complex comes apart, and tensin-3
binds the EGF receptor more. The contact follows Cas phosphotyrosine
and the tensin-3 SH2 domain.

Let mobile phospho-Cas take the SH2 domain of beta1-linked,
actin-coupled tensin-3 from l01_tns4. That SH2 is the one pTyr635
PEAK1 uses in l12_peak1, so the two compete for linked tensin-3.
Cas held on tensin-3 is out of the Cas, SH2D3C and CRK adhesion
complex of l02_cas and out of reach of PTPN12 in l10_ptpn12.
PTPN12 acting on mobile Cas lowers rebinding, which stands in for
the EGF-driven loss of the complex. FAK in the complex and the
switch of the SH2 to the EGF receptor are not resolved.

At fixed linked tensin-3 vary phospho-Cas and compare PEAK1
capture, the CRK complex and Cas dephosphorylation. Held counts one
beta1 tail, tensin-3 and phospho-Cas. PMID 35579278 EV2 Table 3 row
6386, 4.84e4 hepatocyte TNS3 copies, does not give the adhesion
fraction and sets no U.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_tns4 import linked
from runs.contributions.l02_cas import cas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CasOnTensin(SkaPairing):
    source = (
        "PMID 15140944 gives the phosphorylation-dependent complex, "
        "no affinity. Assumed: one phospho-Cas per tensin-3 SH2, "
        "exclusive with PEAK1, 1/(U T) capture and 2 T residence "
        "as for PEAK1 on the same contact. Cas keeps its phosphate "
        "while held."
    )


held = cell.stock(cytosol, "beta1_tns3_phospho_bcar1", U)
parts: tuple[Component, ...] = (
    CasOnTensin(first=linked, second=cas, pair=held).named("l01_tns3_cas_sh2_hold"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
