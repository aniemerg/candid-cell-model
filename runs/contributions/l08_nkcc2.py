"""Optional human thick ascending limb episode, Q13621 RHEA:72395.
Use the TAL topology in CJASN 9:1974–1986 (2014), Fig 1, including
apical K recycling. A finite tubular aliquot differs from the existing
serosal bath for Na/K ATPase and KCC4. Compare entry minus reversal
and pump turnover with equal initial tubular ions and varying ROMK.

Assume equal effective volumes as for NKCC1. Tubular changes from
this pair are -J Na, -2J chloride, and -J + net ROMK efflux K. Shared
cytosol receives the opposite increments. No transepithelial voltage
or paracellular flux prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_nkcc1 import ChlorideLoading
from runs.contributions.l10_nak import potassium_in, sodium_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PotassiumReturn(Component):
    source = (
        "P48048 RHEA:29463. PMC7968143, Kir1.1 gating by internal "
        "protons and PIP2. Assume rapid occupancy without ligand depletion "
        "and 1 U midpoints. Use equal volumes, clamped Vm and positive "
        "parts of the K driving difference as for Kir4.1. Assume "
        "exp(-F Vm/RT)=2 and weak rectification, with half the inward "
        "permeability for outward flux."
    )
    channel: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    tubular: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bias = parameter(2, within=(0.001, 1000))
    permeability = parameter(0.4 / (U * T), nonnegative=True)
    _open = channel * lipid / (1 * U + lipid) / (1 + protons / (1 * U))
    _rate = permeability * _open
    recycle = flow(source=internal, target=tubular,
                   rate=0.5 * _rate * downhill.of(internal, bias * tubular), publish_total=True)
    inward = flow(source=tubular, target=internal,
                  rate=_rate * downhill.of(bias * tubular, internal), publish_total=True)


nkcc2, romk, na, k, cl = (
    cell.stock(cytosol, name, U) for name in (
        "apical_nkcc2", "apical_romk_tetramers", "tal_lumen_na", "tal_lumen_k", "tal_lumen_cl",
    )
)
# Borrow the symmetric fully loaded NKCC1 law, without isoform-specific calibration.
route = ChlorideLoading(active=nkcc2, no=na, ni=sodium_in, ko=k, ki=potassium_in,
                        co=cl, ci=chloride_in).named("nkcc2")
parts: tuple[Component, ...] = (
    route, Access(pool=k).named("tal_luminal_potassium_access"),
    PotassiumReturn(channel=romk, internal=potassium_in, tubular=k, protons=h_in, lipid=pip2),
    *(synthesis(p, 0 * U / T, source="Optional active surface pulse.") for p in (nkcc2, romk)),
    *(degradation(p, 0.1 / T, source="Borrow NKCC1 surface residence.") for p in (nkcc2, romk)),
)
start: dict[Stock, Quantity] = {nkcc2: 0 * U, romk: 0 * U, na: 3 * U, k: 0.5 * U, cl: 3.5 * U}
