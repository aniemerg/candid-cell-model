"""R-HSA-5687105. PMID 22800433, IGF2BP1-mediated MAPK4 repression.
Assume reversible occupation excludes initiation on a stable MAPK4
pulse. The reader competes directly with ACTB transport. Count bound
and free templates together. Already engaged chains can finish.

PMIDs 21177870 and 16973613 support group I PAK activation of ERK4
and its MK5 output. Assume cytosolic PAK3 and latent MK5 shared with
ERK3. Compare HSPB1 marking and actin availability as repression
changes, keeping the existing ACTB masking effect separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l01_mapk6 as relay, l04_igf2bp1 as reader, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Mapk4Binding(CapPartner):
    source = (
        "Borrow reversible RNA binding at 2/(U T), release at 0.5/T. "
        "Cap port represents the message, without specifying a cap contact."
    )


class Erk4Relay(Component):
    source = (
        "Borrow ERK3 unit encounter rates. Resolve Ser186 and one "
        "effective MK5 activating mark, each costing one ATP. Assume "
        "rapid MK5 release and Mg availability."
    )
    pak: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=rate * pak * latent * atp,
                  per_cycle=[move(1, latent, active), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=rate * active * target * atp,
                     per_cycle=[move(1, target, product), move(1, atp, adp)], publish_extent=True)


message, held, engaged, latent, active = (cell.stock(cytosol, key, U) for key in (
    "mapk4_message", "mapk4_igf2bp1", "mapk4_engaged", "latent_erk4", "erk4_p186",
))
parts: tuple[Component, ...] = (
    Mapk4Binding(cap=message, partner=reader.free, occupied=held),
    Access(pool=reader.free).named("igf2bp1_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=latent).named("translate_mapk4"),
    Access(pool=latent).named("latent_erk4_access"),
    # Retirement and MK5 complex formation (l11b_mk5_activated_exit) both draw
    # on the Ser186-marked pool. The owner holds its one allocation policy.
    Access(pool=active).named("erk4_p186_access"),
    Access(pool=relay.target).named("latent_mk5_access"),
    Erk4Relay(pak=relay.pak3, latent=latent, active=active, target=relay.target,
              product=relay.mk5, atp=relay.atp_c, adp=relay.adp_c),
    *(degradation(s, 0.05 / T, source="Assume stable 20 T ERK4 residence in either state.")
      for s in (latent, active)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, held, engaged, latent, active)}
