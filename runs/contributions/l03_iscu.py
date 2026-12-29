"""OPM-Q9BVC4-Q9H1K1, PMID 23508953. MLST8 participates
in mTORC1. Catalysis belongs to mTOR. Phosphorylation at Ser14
stabilizes the cytosolic precursor. Treat the mark as carried
away on the targeting peptide. Preserve two leader inventories
and pool mature scaffolds. No direct matrix action of mTOR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_mpp_fxn import vacant
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l06_gator import active as mtor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ScaffoldSupply(Component):
    source = (
        "Borrow the unit l06_bp1_priming transfer slope. Ignore "
        "precursor dephosphorylation before import. CPX-5641 "
        "dimeric bookkeeping as in l01_niaufx. One available "
        "complement holds two copies each of NFS1, ISD11, ACP "
        "only. Assume one assembly/T with 2 U scaffolds and "
        "1 U complement. Recruit both FXN downstream."
    )
    complex_one: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    mark = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(0.25 / (U * U * T), nonnegative=True)
    stabilize = cycle(rate=mark * complex_one * precursor * atp,
                      per_cycle=[move(1, precursor, protected), move(1, atp, adp)],
                      publish_extent=True)
    join = cycle(rate=pairing * mature * mature * partners,
                 per_cycle=[spend(2, mature), spend(1, partners), form(1, assembled)],
                 publish_extent=True)


# Q9H1K1 mitochondrial isoform only. Keep this inducible cohort
# distinct from basal replacement of pre-existing machinery in
# l01_niaufx. Supply partner sets without either ISCU or FXN.
message = cell.stock(cytosol, "mitochondrial_iscu_mrna", U)
engaged = cell.stock(cytosol, "mitochondrial_iscu_ribosomes", U)
plain = cell.stock(cytosol, "precursor_iscu", U)
marked = cell.stock(cytosol, "precursor_iscu_ps14", U)
mature = cell.stock(matrix, "free_iscu", U)
partners = cell.stock(matrix, "niaufx_complement_without_iscu_or_fxn", U)
route = ScaffoldSupply(complex_one=mtor, precursor=plain, protected=marked,
                       atp=atp_c, adp=adp_c, mature=mature, partners=partners, assembled=vacant).named("iscu_scaffoldsupply")
parts: tuple[Component, ...] = (
    route,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=plain).named("translate_mitochondrial_iscu"),
    Access(pool=plain).named("iscu_marking_access"),
    Access(pool=marked).named("iscu_protected_access"),
    # Complement assembly here and the S-state partition of
    # l03_iscu_states both draw on free matrix ISCU.
    Access(pool=mature).named("free_iscu_access"),
    # Total hepatocyte half-lives (PMID 29449567 row 2226)
    # conflate mature and precursor forms. Use an illustrative
    # twofold lifetime difference relative to unit import time.
    degradation(plain, 0.5 / T, source="Assume 2 T precursor lifetime."),
    degradation(marked, 0.25 / T, source="Assume 4 T after Ser14 modification."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, plain: 0 * U, marked: 0 * U, mature: 0 * U, partners: 0 * U}
for label, cargo in (("iscu", plain), ("iscu_ps14", marked)):
    transit, initial = matrix_delivery(label, cargo, mature)
    parts += transit
    start.update(initial)
# Compare extra transferable clusters at fixed precursor and
# complement while varying mTORC1. Leaders released equal mature
# stock plus twice the cumulative pairing extent, including FXN-vacant sets.
