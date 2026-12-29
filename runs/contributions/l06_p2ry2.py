"""Compare external UTP pulses at fixed BDKRB2 and MCHR2 inputs.
Free plus bound UTP and free plus bound P2Y2 are separately conserved.
Follow additional PIP2 use into equal IP3 and DAG formation and DGKA demand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_bdkrb2 as b
from runs.contributions.l01_mchr2 import bound as mch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UridineResponse(Component):
    source = (
        "P41231 GO:0045030 and GO:0007200. Parr et al PMID 8159738, "
        "human airway P2U receptor expressed in 1321N1 cells, inositol "
        "phosphate response. Assume ATP absent outside, reversible 1:1 "
        "UTP engagement, closed receptor pulse. Borrow MCHR2 capture "
        "1/(U T), off rate 0.5/T and effective Gq coupling for illustration."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    kinins: Stock = reads_amount(U)
    melanin_concentrating: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on_rate * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, engaged)])
    release = cycle(rate=off_rate * engaged,
                    per_cycle=[spend(1, engaged), form(1, receptor), form(1, ligand)])
    # Increment in x/(K+x) for x going from B+M to B+M+P, K = 1 U.
    _base = 1 * U + kinins + melanin_concentrating
    _increment = (1 * U) / _base * engaged / (_base + engaged)
    cleave = cycle(rate=b.response.activity * plc * lipid * _increment,
                   per_cycle=[spend(1, lipid), form(1, dag), form(1, ip3)],
                   publish_extent=True)


# External ligand indexed at the surface interface, isolated from cellular UTP.
utp = cell.stock(cytosol, "outside_utp", U)
free = cell.stock(cytosol, "surface_p2ry2", U)
bound = cell.stock(cytosol, "utp_p2ry2", U)
parts: tuple[Component, ...] = (
    # UTP here and ATP in l10b_p2ry2_atp both engage this receptor, so the
    # free pool is split here, in its owner's file.
    Access(pool=free).named("surface_p2ry2_access"),
    UridineResponse(receptor=free, ligand=utp, engaged=bound, kinins=b.occupied,
                    melanin_concentrating=mch, plc=b.plc, lipid=b.pip2, dag=b.dag, ip3=b.ip3),
)
start: dict[Stock, Quantity] = {free: 1 * U, utp: 0 * U, bound: 0 * U}
