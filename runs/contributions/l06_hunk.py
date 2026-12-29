"""At matched endosomal PI and Rubicon-bound complex II compare
PIKfyve substrate across HUNK input. Keep ATG14 initiation complexes
separate. Count a retained lipid kinase complex with two effective Rubicon
marks, and one additional ATP per PI phosphorylated. Short pulse
before reset of the protein marks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import plain, patch, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RubiconRelief(Component):
    source = (
        "P57058 RHEA:17989 PMID 31752345 HUNK phosphorylation "
        "relieves Rubicon suppression. PMID 19550146 supports distinct "
        "UVRAG-containing complexes. Assume one Rubicon per BECN1, "
        "VPS34, VPS15, UVRAG unit, two effective marks based on the "
        "S44/S92 comparison, and complete relief without dissociation. "
        "Assume 2 T marking at unit inputs and PIKfyve unit rate "
        "for subsequent VPS34 lipid transfer on the late endosome."
    )
    kinase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pi_lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    synthesis = parameter(1 / (U * U * T), nonnegative=True)
    relieve = cycle(rate=transfer * kinase * inhibited * atp,
                    per_cycle=[move(1, inhibited, active), move(2, atp, adp)], publish_extent=True)
    write = cycle(rate=synthesis * active * pi_lipid * atp,
                  per_cycle=[move(1, pi_lipid, product), move(1, atp, adp)], publish_extent=True)


active, held, marked = (cell.stock(cytosol, name, U) for name in (
    "active_hunk", "late_endosomal_uvrag_vps34_rubicon", "late_endosomal_uvrag_vps34_rubicon_2p",
))
parts: tuple[Component, ...] = (
    RubiconRelief(kinase=active, inhibited=held, active=marked, pi_lipid=plain, product=patch,
                  atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional endosome-accessible kinase pulse."),
    degradation(active, 0.05 / T, source="Borrow 20 T endosomal kinase residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U, marked: 0 * U}
