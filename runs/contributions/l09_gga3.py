"""Q9NZ52. PMID 15039775 supports GGA3 involvement in endosomal
EGF sorting and interactions with ubiquitin and TSG101. Assume a
cargo-bound GGA3 handoff to the UBAP1 form of ESCRT-I. Compare
TRAK1-dependent capture and TBC1D3 assembly at fixed uptake. Count
held and sorted in EGFR totals, held also in GGA3 and sorted in
ESCRT-I. Q86VN1 PMID 17057716 supports human VPS36 GLUE-domain
ubiquitin binding. Assume cargo ubiquitin becomes accessible to
GLUE after UBAP1 capture. Joint holds the cargo and both ESCRTs,
including two VPS25 and one VPS36. Vary l11_vps25 core at fixed
VPS25 to compare EGFR arrival with generic endosome selection.
Bulk hepatocyte VPS36 does not specify accessible tetramers. Cargo retains its ubiquitin package.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_vps18 import GATOccupancy, adaptor, enzyme, charged, e2, modified
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ubap1 import free, pi3p
from runs.contributions.l11_vps25 import assembled
from runs.contributions.l12_trak1 import early, late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GgaHandoff(Component):
    source = (
        "Assume one ESCRT-I tetramer per ubiquitinated receptor "
        "and GGA3 displacement on capture. Borrow UBAP1 1 U PI3P "
        "midpoint and encounter scale. Lump downstream machinery "
        "and lysosome entry into 1 T as in TRAK1. This parallel "
        "opportunity assumes Hrs is permissive after handoff."
    )
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    sorted_cargo: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    handoff = cycle(rate=binding * held * machinery * lipid / (1 * U + lipid),
                    per_cycle=[move(1, held, sorted_cargo), spend(1, machinery), form(1, adaptor)])
    # Borrow 1/(U T) ESCRT-II engagement from l11_ubap1.
    # Apply the PI3P gate once, at initial recognition.
    docking = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=docking * sorted_cargo * acceptor,
                    per_cycle=[move(1, sorted_cargo, joint), spend(1, acceptor)])
    deliver = cycle(rate=transit * joint,
                    per_cycle=[move(1, joint, lumen), form(1, machinery), form(1, acceptor)],
                    publish_extent=True)


held = cell.stock(cytosol, "gga3_ub_egfr", U)
sorted_cargo = cell.stock(cytosol, "ubap1_escrt_i_ub_egfr", U)
joint = cell.stock(cytosol, "ubap1_escrt_i_vps36_escrt_ii_ub_egfr", U)
parts: tuple[Component, ...] = (
    Access(pool=early).named("ub_egfr_endosomal_access"),
    Access(pool=held).named("gga3_egfr_access"),
    # ESCRT-II docking here and the direct exit in l09_vps28_egfr both draw on it.
    Access(pool=sorted_cargo).named("l09_escrt_i_egfr_access"),
    GATOccupancy(adaptor=adaptor, cargo=early, held=held, enzyme=enzyme,
                 donor=charged, idle=e2, modified=modified).named("gga3_bind_egfr"),
    GgaHandoff(held=held, adaptor=adaptor, machinery=free, sorted_cargo=sorted_cargo,
               acceptor=assembled, joint=joint, lipid=pi3p, lumen=late),
)
start: dict[Stock, Quantity] = {held: 0 * U, sorted_cargo: 0 * U, joint: 0 * U}
