"""ARF1-dependent TGN cohort of PI3KC2alpha makes Golgi PI3P from PI.

With a mobile kinase pulse compare Golgi PI4P available to OSBP and the
PI4KII branches, which draw on the same Golgi PI, at fixed PITPNB supply.
Each PI3P costs one PI and one ATP. Golgi SAC1, present only after its
conditional export, returns PI and frees the 3-phosphate. Count kinase
once across the mobile, pit and Golgi stocks. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import active as arf1_gtp
from runs.contributions.l11_pik3c2a import mobile
from runs.contributions.l11_pik3c2b import EndosomePiThreeKinase
from runs.contributions.l11_sacm1l import golgi as golgi_sac1, product as golgi_pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TgnKinasePartition(Component):
    source = (
        "R-HSA-1675961 catalyst set PIK3C2A or PIK3C3. Select O00443. "
        "PMID 10766823 perinuclear PI3K-C2alpha with gamma-adaptin and "
        "TGN-46, dispersed by brefeldin A, so capture reads Golgi ARF1-GTP "
        "without consuming it. PIK3C3 complexes stay on the initiation "
        "patch and endosomes. Assume unit ARF1 half response, 0.1/T "
        "capture as for Golgi PI4K2B and the 2 T pit residence of the "
        "same kinase. Clathrin and AP-1 not resolved. Bound kinase is "
        "protected and returns to the mobile pool, whose supply, loss "
        "and sharing stay in l11_pik3c2a. Copies and half-life are cited "
        "there (PMID 35579278, PMID 29449567), no copies/U mapping."
    )
    soluble: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    arrival = parameter(0.1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=arrival * soluble * arf / (1 * U + arf),
                 per_cycle=[move(1, soluble, recruited)], publish_extent=True)
    leave = cycle(rate=release * recruited, per_cycle=[move(1, recruited, soluble)])


class GolgiPiThreeKinase(EndosomePiThreeKinase):
    source = (
        "O00443 RHEA:12709 PI + ATP = PI3P + ADP. PMID 8999962 "
        "recombinant human enzyme phosphorylates PI and PI4P presented "
        "alone. Select PI here, the PI4P branch is R-HSA-1675928. "
        "Borrow the beta isoform 0.12 U ATP midpoint and 1/T turnover "
        "at unit accessible Golgi PI, assumed. Mg and protons buffered."
    )


class GolgiPiThreePhosphatase(Component):
    source = (
        "R-HSA-1676114 Q9NTJ5, monomeric catalyst. PMID 14527956 human "
        "SAC1 phosphatase and its COPI-dependent ER retrieval, "
        "doi:10.1074/jbc.M003923200 rat Sac1 hydrolyses PI3P, PI4P and "
        "PI(3,5)P2 in vitro. Borrow the Golgi PI4P scale of 2/(U T), "
        "relative preference not transferred. Dilute mass action, so "
        "PI4P does not displace PI3P from the enzyme. Water buffered. "
        "Zero without Golgi SAC1, which leaves PI3P and its PI "
        "unavailable to the PI 4-kinases. Enzyme amount, export and "
        "retrieval are owned by l11_sacm1l and l05_orp6. PMID 35579278 "
        "EV2 Table 3 row 9442 estimates 445000 copies per hepatocyte, "
        "PMID 29449567 Data 2 row 4192 half-lives 129.677 and 129.511 h, "
        "whole-cell values with Golgi fraction, copies/U and hours/T "
        "unresolved, so no amount or loss is set from them here."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    hydrolysis = parameter(2 / (U * T), nonnegative=True)
    clear = cycle(rate=hydrolysis * enzyme * substrate,
                  per_cycle=[move(1, substrate, product), form(1, released)], publish_extent=True)


recruited = cell.stock(cytosol, "golgi_active_pik3c2a", U)
pi3p = cell.stock(cytosol, "golgi_pi3p", U)
parts: tuple[Component, ...] = (
    TgnKinasePartition(soluble=mobile, recruited=recruited, arf=arf1_gtp).named("l11b_golgi_pik3c2a_partition"),
    GolgiPiThreeKinase(enzyme=recruited, substrate=golgi_pi, product=pi3p,
                       atp=atp_c, adp=adp_c).named("l11b_golgi_pik3c2a_pi3p"),
    GolgiPiThreePhosphatase(enzyme=golgi_sac1, substrate=pi3p, product=golgi_pi,
                            released=phosphate_c).named("l11b_golgi_sac1_pi3p"),
)
start: dict[Stock, Quantity] = {recruited: 0 * U, pi3p: 0 * U}
