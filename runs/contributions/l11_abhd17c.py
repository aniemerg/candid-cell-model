"""An active NRAS molecule can leave the surface before losing GTP.

Compare SHOC2 complex formation at fixed wild-type NRAS-GTP. Count one
bound guanine nucleotide per internal molecule. After hydrolysis the
shared DHHC9 branch can restore access to SOS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l07_shoc2 import nras
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_abhd17a import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InternalRas(Component):
    source = (
        "Q6PCB6 RHEA:19233 PMID 26701913 ABHD17 family NRAS palmitate "
        "turnover and localization. Restrict this pulse to free GTP-bound "
        "substrate without inferring isoform selectivity. Borrow ABHD17A "
        "cleavage and wild-type l11_nras intrinsic hydrolysis scales. "
        "Assume no internal GAP or SHOC2 access and GDP return before "
        "reacylation. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    intrinsic = parameter(0.05 / T, nonnegative=True)
    detach = cycle(rate=cleavage * enzyme * surface,
                   per_cycle=[move(1, surface, loaded), form(1, lipid)], publish_extent=True)
    reset = cycle(rate=intrinsic * loaded, per_cycle=[move(1, loaded, inactive), form(1, pi)])


enzyme = cell.stock(cytosol, "active_membrane_abhd17c", U)
loaded = cell.stock(cytosol, "depalmitoylated_nras_gtp", U)
parts: tuple[Component, ...] = (
    InternalRas(enzyme=enzyme, surface=nras, loaded=loaded, inactive=internal, lipid=palmitate, pi=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional membrane enzyme pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T active lifetime from ABHD17A."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, loaded: 0 * U}
