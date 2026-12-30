"""Q96H20. Exchange VPS22 (SNF8) between ESCRT-II core and cytosol.

PMID 16973552 and l11_vps25 count one SNF8 per VPS36 core, retained
on VPS25 loading. Resolve the existing core without seeding another.
Count SNF8 across free, core and assembled, correcting for free turnover.
At fixed DAG and dilute TRPC6 compare early ion entry and pump demand
with or without initial free SNF8. Each increment comes from its own bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_trpc6 import opened, sodium_out, sodium_in, bath, calcium
from runs.contributions.l11_vps25 import core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreExchange(BAF45Binding):
    source = "Assume reversible core exchange at 1/(U T) and 0.5/T on the VPS25 loading scale."


class Trpc6Gain(Component):
    source = (
        "PMID 23171048, heterologous whole-cell currents and surface labeling. "
        "Represent potentiation as extra flux per conducting channel, without "
        "assigning a single-channel mechanism or changing trafficking. Assume "
        "rapid free SNF8 binding with negligible depletion, half at the 0.5 U "
        "core scale. Cap extra flux at one l08_trpc6 baseline for each ion."
    )
    regulator: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    gain = parameter(0.15 / (U * T), nonnegative=True)
    _extra = gain * conducting * regulator / (half + regulator)
    sodium = flow(source=na_out, target=na_in, rate=_extra * na_out, publish_total=True)
    calcium_entry = flow(source=ca_out, target=ca_in, rate=_extra * ca_out, publish_total=True)


free = cell.stock(cytosol, "free_snf8", U)
vps36 = cell.stock(cytosol, "free_vps36", U)
start: dict[Stock, Quantity] = {free: 0 * U, vps36: 0 * U}
parts: tuple[Component, ...] = (
    CoreExchange(scaffold=vps36, partner=free, assembled=core).named("snf8_coreexchange"),
    RemodelerAccess(pool=core).named("vps22_vps36_access"),
    RemodelerAccess(pool=free).named("free_snf8_access"),
    synthesis(free, 0.025 * U / T, source="Assume replacement of 5% of reference core equivalents per T."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime with protection in core."),
    Trpc6Gain(regulator=free, conducting=opened, na_out=sodium_out, ca_out=bath,
              na_in=sodium_in, ca_in=calcium),
)


# SNF8 (UniProt Q96H20, GO:0016247) supplies the cytosol pool read by CoreExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SNF8", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
