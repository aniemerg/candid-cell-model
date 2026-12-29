"""UPM-O75390. Citrate synthase precursor: import, or SIFI and the proteasome.

UniProt O75390 PTM (PMID 38297121, Haakonsen et al. 2024, human
cells): under mitochondrial stress the citrate synthase precursor is
ubiquitinated in the cytoplasm by the SIFI complex before import and
is degraded. UBR4 starts the chain and KCMF1 extends or branches it.

Matrix citrate synthase of l03_pdk4 was supplied as finished enzyme
by l03_cskmt, so nothing upstream of the matrix could change it. Here
that one supply moves to a cytosolic precursor. The precursor crosses
TOM, TIM23 and the PAM motor and is cleaved by MPP through the shared
matrix_delivery route of l03_tfam_import, arriving as the unmarked
enzyme. While it waits for an entry site it is also a client of the
active UBR4-KCMF1 ligase of l09_ubr4. A tagged precursor goes to the
shared proteasome of l09_turnover and never becomes enzyme.

Another component sees matrix citrate synthase, and with it citrate
formation, now fall when entry sites, TIM23 slots, the motor or MPP
are short, because waiting precursor is destroyed instead of stored.
The ubiquitinated form differs from the original pool only in fate:
same chain, no import. Precursor made equals enzyme delivered plus
import intermediates plus tagged, proteasome-bound and digested
chains. Homodimer closure after import (PMID 31141475) is taken as
fast and is not resolved. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l03_cskmt import loss
from runs.contributions.l03_dele1_hri import fragment
from runs.contributions.l03_pdk4 import cs
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_ubr4 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class PrecursorCommitment(Component):
    source = (
        "PMID 38297121, qualitative. No rate is taken from it. Assume "
        "0.05/T at unit ligase, unit donor package and dilute "
        "precursor, a tenth of the l03_sifi hazard for the DELE1 "
        "octamer, so that about 5% of new precursor is lost at rest "
        "against the 1/T capture by a free entry site. One saturable "
        "site with a 1 U midpoint, shared with the octamer. One donor "
        "package per chain undercounts chain length. Ligase retained."
    )
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    commitment = parameter(0.05 / (U * T), nonnegative=True)
    commit = cycle(
        rate=commitment * ligase * package * client / (1 * U + client + rival),
        per_cycle=[spend(1, client), spend(1, package), form(1, tagged)],
        publish_extent=True,
    )


precursor = cell.stock(cytosol, "citrate_synthase_precursor", U)
tagged = cell.stock(cytosol, "sifi_tagged_citrate_synthase_precursor", U)
occupied = cell.stock(cytosol, "proteasome_citrate_synthase_precursor", U)
products = cell.stock(cytosol, "citrate_synthase_precursor_peptides", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("cs", precursor, cs)
parts += (
    synthesis(
        precursor, loss * (1.05 * U),
        source=(
            "The one supply of citrate synthase, moved here from "
            "l03_cskmt. Balances 1 U of matrix enzyme at the measured "
            "hepatocyte loss (PMID 29449567 row 1044) plus the 5% "
            "taken by SIFI at rest. Effective; no Translation makes CS."
        ),
    ),
    p.Access(pool=precursor).named("l03_cs_precursor_access"),
    PrecursorCommitment(ligase=active, package=donor, client=precursor, rival=fragment,
                        tagged=tagged).named("l03_sifi_cs_precursor_commitment"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03_deliver_cs_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03_process_cs_precursor"),
)
# Illustrative: occupy entry sites with a PINK1 or TOMM40 pulse, or lower
# the PAM motor, and compare matrix citrate synthase and citrate with and
# without active ligase. The resting precursor pool is near 0.0013 U.
start.update({precursor: 0.0013 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U})
