"""R-HSA-9033524. Follow the long SCPx isoform through TYSND1
processing. Keep released SCP2 in the matrix, separate from cytosolic
l11_scp2. At fixed pristanoyl and straight-chain pulses vary TYSND1
and compare ACAA1 access to free CoA. One branched C19 ester and
one CoA give branched C16 and propionyl esters. Count one thiolase
and one carrier domain in each full-length chain including held.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l01_hsd17b4 as dbp
from runs.contributions.l06_amacr import enoyl
from runs.contributions.l06_hsd17b4_cut import dh, hyd
from runs.contributions.l06_tysnd1 import active, MatrixProcessing
from runs.contributions.l08_acot4 import coa, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScpxProcessing(MatrixProcessing):
    source = (
        "P22307 PMID 22002062. Borrow ACAA1 encounter and cleavage "
        "time. Count one N-terminal thiolase domain and one C-terminal "
        "carrier after processing."
    )


class BranchedShortening(Component):
    source = (
        "PMID 9245689 SCPx thiolysis of 3-oxopristanoyl-CoA and "
        "J Lipid Res S0022-2275(20)33365-4 pristanate intermediates. "
        "Assume HSD17B4 unit kinetics on the branched cohort, common "
        "NAD and CoA, no cofactor channeling. Assume equal intact and "
        "released thiolase activity on the ACAA1 reference scale, "
        "rapid assembly and no activity during protease capture."
    )
    whole: Stock = reads_amount(U)
    hyd: Stock = reads_amount(U)
    dh: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    propionyl: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    hydrate = flow(source=unsaturated, target=hydroxy,
                   rate=dbp.route.hydration * (whole + hyd) * unsaturated, publish_total=True)
    oxidize = cycle(rate=dbp.route.oxidation * (whole + dh) * hydroxy * nad,
                    per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True)
    shorten = cycle(rate=activity * (intact + cut) * keto * coa,
                    per_cycle=[move(1, keto, propionyl), move(1, coa, shorter)], publish_extent=True)


full, held, cut, carrier, hydroxy, keto, shorter, propionyl = states = tuple(
    cell.stock(peroxisome, name, U) for name in (
        "full_length_scpx", "tysnd1_scpx", "scpx_thiolase", "released_scp2",
        "hydroxypristanoyl_coa", "oxopristanoyl_coa", "trimethyltridecanoyl_coa", "propionyl_coa",
    )
)
parts: tuple[Component, ...] = (
    ScpxProcessing(enzyme=active, precursor=full, held=held, mature=cut, peptide=carrier),
    BranchedShortening(whole=dbp.active, hyd=hyd, dh=dh, intact=full, cut=cut,
                       unsaturated=enoyl, hydroxy=hydroxy, keto=keto, nad=dbp.nad,
                       nadh=dbp.nadh, coa=coa, shorter=shorter, propionyl=propionyl),
    Access(pool=full).named("full_length_scpx_access"),
    synthesis(full, 0 * U / T, source="Optional mature matrix SCPx delivery."),
    *(degradation(s, 0.05 / T, source="Borrow 20 T ACAA1 residence for free domains.")
      for s in (full, cut, carrier)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
