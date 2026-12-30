"""MAR03237. PMID 10832093 found recombinant human LCAD
effective with cis-5-tetradecenoyl-CoA, a poor VLCAD substrate.
Select the existing conditional LCAD cohort. Choose HADHA/B
for hydration, oxidation and cleavage in the direct branch.
P42126 ECI1 brings the resulting cis-3 bond to trans-2.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LcadEntry, LongHydroxyTransfer, LongSplit, sites, lcad, c12_enoyl
from runs.contributions.l03_oleate import c14
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnoylIsomerization(Component):
    source = (
        "EC 5.3.3.8. Select forward flux with ECHS1 withdrawal. "
        "Assume one T at unit active sites, matching hydration. "
        "No ETF or NAD consumption during isomerization."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    rearrange = flow(source=cis, target=trans, rate=activity * enzyme * cis, publish_total=True)


enoyl, hydroxy, keto = (
    cell.stock(matrix, f"{prefix}_cis_5_c14_coa", U)
    for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
)
cis = cell.stock(matrix, "cis_3_dodecenoyl_coa", U)
active = cell.stock(matrix, "active_eci1", U)
# ECI1 forms a 3-chain enzyme. Mature ECI1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
eci1_assembly = homomer(
    "ECI1", matrix, active, ((1, 1, 2), (1, 2, 3)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P42126 (ECI1), RHEA:45900. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Borrow saturated C14 rates. Compared with C14:0, the following
# C12 passage bypasses one dehydrogenation and two ETF reductions.
parts: tuple[Component, ...] = (
    LcadEntry(active=lcad, donor=c14, enoyl=enoyl, oxidized=ref.oxidized,
              radical=ref.radical).named("lcad_n9_c14"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_n9_c14"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=cis, c2=ref.acetyl_coa).named("hadhb_n9_c14"),
    EnoylIsomerization(enzyme=active, cis=cis, trans=c12_enoyl),
    # Non-dividing hepatocyte ECI1 half-lives 188.746 and 171.829 h,
    # PMID 29449567 row 5788, mean on a 10 min per T clock.
    synthesis(eci1_assembly.chain, 0.693147 / (180.2875 * 6 * T) * (1 * U), source="Assume balanced unit ECI1 delivery."),
    degradation(active, 0.693147 / (180.2875 * 6 * T), source="Measured hepatocyte half-life, PMID 29449567 row 5788."),
)
start: dict[Stock, Quantity] = {active: 1 * U, enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U, cis: 0 * U}


# ECI1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ECI1", eci1_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *eci1_assembly.parts)
start.update(eci1_assembly.start)
