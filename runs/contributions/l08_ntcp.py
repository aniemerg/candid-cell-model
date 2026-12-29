"""MAR01855. PMID 8132774 reports apparent human NTCP
taurocholate Km 6 µM in oocytes. Use the OATP1B1 sinusoidal
scale 1 µM/U. doi:10.1152/physrev.00027.2002 supports two Na
per bile salt, correcting the single sodium in this reconstruction.

MAR01862. Select hepatic NTCP. For competition adopt the same
study's TCA and GCA Km (19.8 and 15.8 µM) in Suga 2019 Table 4,
ref 45, https://tohoku.repo.nii.ac.jp/record/128491/files/190327-Suga-540-1.pdf
Keep 6 µM as an alternate single-substrate scale. Assume equal
maximal rates and sodium dependence. Compare ABCA8 return and
BSEP output with varied sinusoidal GCA, counting each conjugate
separately and both carriers' contributions to net GCA input.

MAR01866. Use the same Table 4 NTCP TCDCA Km 8.12 µM.
Compare the relative contributions of BAAT and sinusoidal import
to BSEP substrate under changing sodium drive. Each TCDCA entry
here consumes one sinusoidal TCDCA and two outside Na, unlike
OATP1B1-mediated uptake.

MAR01867. Use GCDCA Km 10.9 µM from the same NTCP column.
Compare bicarbonate loss and sodium pump demand for equal
sinusoidal GCDCA as OATP1B1 competes. Only sodium-linked GCDCA
entry debits two Na per delivery. Count secreted conjugate in
the corresponding canalicular sink.

MAR05435. Suga Table 4 NTCP TLCA Km 6.50 µM. Compare
sulfation and available PAPS at matched TCA load. Include free
TLCA, SULT2A1-bound TLCA and TLCA sulfate in the balance, and
count two sodium ions entering per free TLCA delivered.

MAR05436. Suga Table 4 NTCP GLCA Km 4.87 µM. Vary GLCA
at matched TLCA, comparing both uptake and sulfate partitioning
under shared SULT2A1 and PAPS. Track the glycine conjugate in
sinusoid, cytosol and sulfate independently of the taurine form.

MAR05437. Suga Table 4 NTCP TUDCA Km 9.53 µM. Compare
TUDCA output via BSEP with equal incoming salt as external sodium
varies. Debit two sodium ions for each NTCP event. OATP1B1 demand
uses the same sinusoidal substrate and a separate bicarbonate pool.

MAR05438. Suga Table 4 NTCP GUDCA Km 13 µM. Compare
TUDCA partition across cytosol and canaliculus as its glycine
counterpart occupies shared NTCP. Count the common sodium debit
across incoming species and keep the two bile conjugates separate.

For an optional hepatocyte pulse vary basolateral NTCP at fixed
OATP1B1, BSEP and ABCA8. Compare canalicular secretion, bicarbonate
return and Na pump demand. Track taurocholate independently in
sinusoidal, cytosolic and canalicular pools, with two sodium entering
per NTCP event. No direct ATP debit assigned to symport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_oatp1b1 import gca, gca_in, tca, tca_in
from runs.contributions.l08_oatp1b1 import tcdca, tcdca_in
from runs.contributions.l08_oatp1b1 import gcdca, gcdca_in
from runs.contributions.l05_tlca import tlca
from runs.contributions.l10_sult2a1 import glca
from runs.contributions.l08_oatp1b1 import tudca, sinusoid
from runs.contributions.l08_oatp1b1 import gudca, gly_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticBileSymport(Component):
    source = (
        "Assume maintained inward electrical drive, 3 U Na midpoint "
        "and Hill slope two as for NaDC3, with OATP1B1-like 1/T "
        "saturated turnover. No voltage or pH feedback."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    tcdca_i: Stock = reads_amount(U)
    tcdca_o: Stock = reads_amount(U)
    tcdca_half = parameter(8.12 * U, within=(0.001, 1000))
    gcdca_i: Stock = reads_amount(U)
    gcdca_o: Stock = reads_amount(U)
    gcdca_half = parameter(10.9 * U, within=(0.001, 1000))
    tlca_i: Stock = reads_amount(U)
    tlca_o: Stock = reads_amount(U)
    tlca_half = parameter(6.5 * U, within=(0.001, 1000))
    glca_i: Stock = reads_amount(U)
    glca_o: Stock = reads_amount(U)
    glca_half = parameter(4.87 * U, within=(0.001, 1000))
    tudca_i: Stock = reads_amount(U)
    tudca_o: Stock = reads_amount(U)
    tudca_half = parameter(9.53 * U, within=(0.001, 1000))
    gudca_i: Stock = reads_amount(U)
    gudca_o: Stock = reads_amount(U)
    gudca_half = parameter(13 * U, within=(0.001, 1000))
    gly_half = parameter(15.8 * U, within=(0.001, 1000))
    half = parameter(19.8 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * carrier * no * no / (9 * U * U + no * no) / (
        1 + to / half
        + tcdca_o / tcdca_half
        + gcdca_o / gcdca_half
        + tlca_o / tlca_half
        + glca_o / glca_half
        + tudca_o / tudca_half
        + gudca_o / gudca_half + go / gly_half
    )
    tcdca_uptake = cycle(
        rate=_capacity * tcdca_o / tcdca_half,
        per_cycle=[move(1, tcdca_o, tcdca_i), move(2, no, ni)], publish_extent=True,
    )
    gcdca_uptake = cycle(
        rate=_capacity * gcdca_o / gcdca_half,
        per_cycle=[move(1, gcdca_o, gcdca_i), move(2, no, ni)], publish_extent=True,
    )
    tlca_uptake = cycle(
        rate=_capacity * tlca_o / tlca_half,
        per_cycle=[move(1, tlca_o, tlca_i), move(2, no, ni)], publish_extent=True,
    )
    glca_uptake = cycle(
        rate=_capacity * glca_o / glca_half,
        per_cycle=[move(1, glca_o, glca_i), move(2, no, ni)], publish_extent=True,
    )
    tudca_uptake = cycle(
        rate=_capacity * tudca_o / tudca_half,
        per_cycle=[move(1, tudca_o, tudca_i), move(2, no, ni)], publish_extent=True,
    )
    gudca_uptake = cycle(
        rate=_capacity * gudca_o / gudca_half,
        per_cycle=[move(1, gudca_o, gudca_i), move(2, no, ni)], publish_extent=True,
    )
    gly_uptake = cycle(rate=_capacity * go / gly_half,
                       per_cycle=[move(1, go, gi), move(2, no, ni)], publish_extent=True)
    uptake = cycle(rate=_capacity * to / half,
                   per_cycle=[move(1, to, ti), move(2, no, ni)], publish_extent=True)


tlca_in = cell.stock(cytosol, "sinusoidal_tlca", U)
glca_in = cell.stock(cytosol, "sinusoidal_glca", U)
active = cell.stock(cytosol, "sinusoidal_slc10a1_sites", U)
parts: tuple[Component, ...] = (
    HepaticBileSymport(carrier=active, ni=sodium_in, no=sodium_out, ti=tca, to=tca_in,
                       tcdca_o=tcdca_in, tcdca_i=tcdca,
                       gcdca_o=gcdca_in, gcdca_i=gcdca,
                       tlca_o=tlca_in, tlca_i=tlca,
                       glca_o=glca_in, glca_i=glca,
                       tudca_o=sinusoid, tudca_i=tudca,
                       gudca_o=gly_in, gudca_i=gudca,
                       go=gca_in, gi=gca),
    Access(pool=gly_in).named("sinusoidal_gudca_access"),
    Access(pool=sinusoid).named("sinusoidal_tudca_access"),
    Access(pool=gcdca_in).named("sinusoidal_gcdca_access"),
    Access(pool=tcdca_in).named("sinusoidal_tcdca_access"),
    Access(pool=gca_in).named("sinusoidal_glycocholate_access"),
    Access(pool=tca_in).named("sinusoidal_taurocholate_access"),
    synthesis(active, 0 * U / T, source="Conditional hepatocyte NTCP delivery."),
    degradation(active, 0.1 / T, source="Borrow OATP1B1 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, glca_in: 0 * U, tlca_in: 0 * U}
