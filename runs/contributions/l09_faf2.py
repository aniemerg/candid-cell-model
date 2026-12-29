"""Q96CS3. PMIDs 17043353 and 18835813, mammalian sterol-sensitive
gp78 tagging of INSIG1 and UBXD8-dependent VCP extraction. Use an
optional ER gp78 cohort with permissive fatty-acid state. Protect
SCAP-bound INSIG1. Assume committed tagged sites cannot rebind SCAP.
Only UBAC2-retained FAF2 is accessible. Compare free sites for SCAP,
droplet recruitment and proteasome access for extracted clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_ubac2 import held, motor, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_insig1 import insig1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ExtractInsig(Component):
    source = (
        "One tagged site per ER FAF2 unit, 1/(U T) binding and "
        "0.5/T escape as for UBAC2. Borrow VCP 1/(U² T) extraction "
        "and one representative ATP hydrolysis, water buffered. "
        "Return intact UBAC2-FAF2 and retain the motor."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * adaptor * client,
                 per_cycle=[move(1, client, bound), spend(1, adaptor)])
    leave = cycle(rate=escape * bound, per_cycle=[move(1, bound, client), form(1, adaptor)])
    extract = cycle(rate=activity * bound * motor * atp,
                    per_cycle=[move(1, bound, released), form(1, adaptor), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


gp78, tagged, bound, released, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_active_gp78", "er_tagged_insig1", "faf2_tagged_insig1", "extracted_insig1",
        "proteasome_insig1", "insig1_peptide_equivalents",
    )
)
# Borrow the SPOP single donor-package approximation at unit inputs.
parts: tuple[Component, ...] = (
    Tagging(ligase=gp78, donor=donor, client=insig1, tagged=tagged).named("gp78_tag_insig1"),
    ExtractInsig(adaptor=held, client=tagged, bound=bound, motor=motor,
                 released=released, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=held).named("ubac2_faf2_access"),
    Access(pool=bound).named("faf2_insig1_access"),
    # l09_gp78_vcp extracts tagged INSIG1 beside FAF2 docking. One policy, published here.
    Access(pool=tagged).named("er_tagged_insig1_access"),
    Delivery(extracted=released, available=free, occupied=busy).named("deliver_insig1"),
    Process(bound=busy, free=free, products=products).named("process_insig1"),
    synthesis(gp78, 0 * U / T, source="Optional active ER ligase pulse."),
    degradation(gp78, 0.1 / T, source="Assume 10 T lifetime as for SPOP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
