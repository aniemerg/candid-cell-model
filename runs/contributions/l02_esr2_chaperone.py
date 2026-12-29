"""R-HSA-9709547. PMIDs 11162936, 19274700, 12943986, 11478682.
Select full-length ESR2, E2 and a mobile receptor fraction. Compare
SULT1E1 conjugation and ESR1-driven TFF1 at matched E2 and p23 with
and without an ESR2 monomer pulse. Count one HSP90 dimer and p23
in ready and engaged. Count one E2 in engaged and released, two in
each nuclear dimer. Stop before beta-specific promoter selection.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_esr1_chaperone as alpha
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class BetaEstrogenLoading(alpha.EstrogenLoading):
    source = (
        "Use ESR1 pulse kinetics as a controlled comparison, including "
        "one effective ATP hydrolysis per release and two liganded "
        "chains per nuclear dimer. No inferred affinity difference, "
        "constitutive ligand-free activation or ongoing replacement."
    )


receptor, ready, engaged, released = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "unliganded_esr2", "esr2_hsp90_p23", "esr2_hsp90_p23_e2", "esr2_e2",
    )
)
esr2 = cell.stock(nucleus, "esr2_e2_homodimer", U)
parts: tuple[Component, ...] = (
    Access(pool=alpha.p23).named("ptges3_receptor_access"),
    Access(pool=engaged).named("esr2_hsp90_access"),
    BetaEstrogenLoading(receptor=receptor, dimer=alpha.empty, p23=alpha.p23,
                        ready=ready, ligand=alpha.estradiol, engaged=engaged,
                        released=released, nuclear=esr2, atp=alpha.atp_c,
                        adp=alpha.adp_c, pi=alpha.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, esr2)}
