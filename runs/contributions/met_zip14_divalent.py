"""Surface ZIP14 couples manganese entry to bicarbonate while zinc competes.

Q15043, GO:0005384 and GO:0005385, PMIDs 27231142 and 15642354.
Use one aggregate surface population, without multiplying its amount
by the number of manganese-transporting isoforms. GO:0140410 with
CHEBI:29035, PMID 31699897 supports bicarbonate cotransport for Mn(II).
Use 1 bicarbonate per manganese by assumption. This leaves a net +1
charge inward with the potential imposed. The zinc arm uses a fixed
permissive drive. Its counterions and membrane charge are unresolved.
The symport annotation does not add a second manganese route.

The optional manganese bath is distinct from the DMT1 endosomal
cohort. Its zero start indicates unspecified input. Release Mn into
the pool used by TMEM165. ZIP4 and ZIP14 draw zinc from one bath
and supply one exchangeable cytosolic pool. Treat these amounts as
proxies for the available fractions of the ions. Use a 1 U scale per
bicarbonate and assume independent anion occupancy. These choices
have no free-concentration calibration.

Use the sum of the two mature outputs from bl_ost_slc39a14.
Their existing client owns delivery through ER processing and loss
of both free forms. Assume rapid access to the cell surface.
An illustrative fraction of 0.5 of either form is active there.
No catalytic or targeting advantage is assigned to the tracked
glycan. No additional protein is made, sequestered or degraded.

Approximate rapid competition with a single site per accessible
molecule. Substrate occupancy uses one common denominator. The sum
of the fluxes cannot exceed the largest turnover times accessible
enzyme. Midpoints in U and turnover coefficients in 1/T are
assumptions. They do not establish physiological selectivity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.bl_ost_slc39a14 import client
from runs.contributions.l02_slc4a7 import outside as bicarbonate_out
from runs.contributions.l08_zinc import mobile as zinc
from runs.contributions.l09_tmem165 import mn
from runs.contributions.l09_zip4 import outside as zinc_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZIP14Entry(Component):
    source = (
        "Q15043, GO:0005384, GO:0005385, GO:0140410. "
        "Assume common catalytic access for the plain and processed "
        "forms. Collapse rapid binding into competition for free sites."
    )
    plain: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    mn_out: Stock = reads_amount(U)
    mn: Stock = reads_amount(U)
    zinc_out: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    bicarbonate_out: Stock = reads_amount(U)
    bicarbonate: Stock = reads_amount(U)
    accessible = parameter(0.5, within=(0, 1))
    manganese_half = parameter(1 * U, within=(0.001, 1000))
    zinc_half = parameter(1 * U, within=(0.001, 1000))
    bicarbonate_half = parameter(1 * U, within=(0.001, 1000))
    manganese_turnover = parameter(1 / T, nonnegative=True)
    zinc_turnover = parameter(1 / T, nonnegative=True)
    _sites = accessible * (plain + processed)
    _manganese = mn_out / manganese_half
    _zinc = zinc_out / zinc_half
    _free = _sites / (1 + _manganese + _zinc)
    _anion = bicarbonate_out / (bicarbonate_half + bicarbonate_out)
    import_manganese = cycle(
        rate=manganese_turnover * _free * _manganese * _anion,
        per_cycle=[move(1, mn_out, mn), move(1, bicarbonate_out, bicarbonate)],
        publish_extent=True,
    )
    import_zinc = cycle(
        rate=zinc_turnover * _free * _zinc,
        per_cycle=[move(1, zinc_out, zinc)], publish_extent=True,
    )


mn_out = cell.stock(cytosol, "external_manganese", U)
parts: tuple[Component, ...] = (
    ZIP14Entry(
        plain=client.plain, processed=client.processed,
        mn_out=mn_out,
        mn=mn,
        zinc_out=zinc_out,
        zinc=zinc,
        bicarbonate_out=bicarbonate_out,
        bicarbonate=bicarbonate,
    ).named("met_zip14_divalent"),
)
start: dict[Stock, Quantity] = {mn_out: 0 * U}
