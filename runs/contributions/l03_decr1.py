"""MAR03293. Select the cis-3,cis-6 C12 intermediate of
linoleate oxidation. ECI1 positions the initial cis-3 bond.
C12 cleavage then supplies cis-4 C10 for LCAD (PMID 10832093).
DECR1 Q16698 reduces the conjugated diene to trans-3 before
ECI1 delivers trans-2. P42126 PMIDs 26474213 and 7818490
support both ECI1 geometries with preference for cis-3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.bridge_supply import assemble_supply
from runs.contributions import l03_acads as ref
from runs.contributions.l03_c10 import enoyl as target
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad, LcadEntry
from runs.contributions.l03_oleate_c14 import EnoylIsomerization, active as eci1
from runs.contributions.l03_p5cs import nadp, nadph
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DieneReturn(Component):
    source = (
        "Assume one T for DECR1 at unit cofactors and half the "
        "cis-3 coefficient for trans-3 isomerization. Buffer H+."
    )
    reductase: Stock = reads_amount(U)
    isomerase: Stock = reads_amount(U)
    diene: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    reduce = cycle(rate=activity * reductase * diene * donor,
                   per_cycle=[move(1, diene, three), move(1, donor, spent)], publish_extent=True)
    position = flow(source=three, target=two, rate=transfer * isomerase * three, publish_total=True)


active, c12, enoyl, hydroxy, keto, c10, diene, three = (
    cell.stock(matrix, name, U) for name in (
        "active_decr1", "cis_3_6_dodecadienoyl_coa", "trans_2_cis_6_c12_coa",
        "hydroxy_3s_cis_6_c12_coa", "oxo_3_cis_6_c12_coa", "cis_4_decenoyl_coa",
        "trans_2_cis_4_c10_coa", "trans_3_decenoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    EnoylIsomerization(enzyme=eci1, cis=c12, trans=enoyl).named("eci1_n6_c12"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_n6_c12"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c10, c2=ref.acetyl_coa).named("hadhb_n6_c12"),
    LcadEntry(active=lcad, donor=c10, enoyl=diene, oxidized=ref.oxidized,
              radical=ref.radical).named("lcad_n6_c10"),
    DieneReturn(reductase=active, isomerase=eci1, diene=diene, three=three,
                two=target, donor=nadph, spent=nadp).named("decr1_dienereturn"),
    # Non-dividing hepatocyte DECR1 half-lives 212.985 and 236.999 h,
    # PMID 29449567 row 1198, mean on a 10 min per T clock.
    synthesis(active, 0.693147 / (224.992 * 6 * T) * (1 * U), source="Assume balanced unit matrix DECR1 delivery."),
    degradation(active, 0.693147 / (224.992 * 6 * T), source="Measured hepatocyte half-life, PMID 29449567 row 1198."),
)
# C12 to trans-2 C10 yields C2, NADH and two ETF radicals but
# draws one NADPH from the same pool as matrix GSR.
start: dict[Stock, Quantity] = {
    active: 1 * U, c12: 0 * U, enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U,
    c10: 0 * U, diene: 0 * U, three: 0 * U,
}


# Human DECR1, UniProtKB 2026_04 Q16698. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB Q16698, RHEA:45912, reviewed subunit annotation, PMID 15531764.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
decr1_assembly, expression_birth = assemble_supply(
    parts, "DECR1", active, matrix, ((1, 1, 2), (2, 2, 4)),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="DECR1 precursor loss is illustrative. UniProtKB Q16698 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
