"""O94905. PMID 19240031 and PMC3129221 support stimulus-dependent
IP3R recognition by ERLIN1:ERLIN2 and RNF170. Use open ITPR1 as an
activation proxy. PMID 18955483 finds heterogeneous ubiquitin chains.
Follow one degradative package on one subunit per committed channel
and retain three unassigned subunits as inactive material. Compare
Ca release and SERCA ATP use at fixed IP3 and varying erlin pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_itpr1 import opened, closed
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_vcp import Extraction, motor, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErlinSelection(Component):
    source = (
        "One erlin oligomer per captured channel. Assume immediate "
        "silencing on capture, escape to closed state and rapid "
        "RNF170 docking. Borrow unit-input capture and transfer times "
        "of 1 T from ERAD. Use the ITPR1 closing scale for escape. "
        "Commit to disassembly before motor extraction."
    )
    receptor: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * receptor * channel,
                 per_cycle=[move(1, channel, held), spend(1, receptor)])
    abort = cycle(rate=release * held,
                  per_cycle=[move(1, held, resting), form(1, receptor)])
    tag = cycle(rate=commitment * held * ligase * package,
                per_cycle=[move(1, held, tagged), spend(1, package), form(1, receptor),
                           form(3, residual)], publish_extent=True)


erlin, ligase, held, tagged, residual, released, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "erlin1_erlin2_oligomers", "er_rnf170", "erlin_held_itpr1", "tagged_itpr1_subunit",
        "residual_itpr1_subunits", "extracted_itpr1", "proteasome_itpr1", "itpr1_peptide_units",
    )
)
# Four subunits per held tetramer. Count individual subunits thereafter.
# Use VCP budget proxy, with no additional generic ERAD extraction.
parts: tuple[Component, ...] = (
    ErlinSelection(receptor=erlin, channel=opened, held=held, resting=closed, ligase=ligase,
                   package=donor, tagged=tagged, residual=residual),
    Access(pool=opened).named("open_itpr1_access"),
    Access(pool=held).named("erlin_itpr1_access"),
    Extraction(motor=motor, attached=tagged, released=released, atp=atp_c, adp=adp_c).named("extract_itpr1"),
    Delivery(extracted=released, available=free, occupied=busy).named("deliver_itpr1"),
    Process(bound=busy, free=free, products=products).named("process_itpr1"),
    synthesis(ligase, 0 * U / T, source="Optional RNF170 pulse."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T motor lifetime."),
)
# Fixed erlin cohort. Hepatocyte ERLIN2 hours cannot map directly to T.
start: dict[Stock, Quantity] = {s: 0 * U for s in (erlin, ligase, held, tagged, residual, released, busy, products)}
