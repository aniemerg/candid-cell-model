"""A runnable SC03 projection of free-queuine entry, tRNA processing and decoding.

This replaces the pooled His/Asn exchange, three independent TGT requests,
the old illustrative glycosylation rates and the corresponding protein
maintenance rates for this experiment. It must not be appended to those
processes. The existing shared inventory, heterodimer assembly class,
decoding rule, turnover support and engine are used in place.

Only here 1 T = 1 h and 1 U = 0.94 amol at the reference volume. All stocks
are amounts per average cell. Growth dilution is a continuous population
description. Loss of a modified tRNA is matched by a new G34 carrier.
"""
from dataclasses import dataclass, replace

from cellmodel import (Component, Stock, T, U, accurate, compose, cycle, derive, external,
                       flow, form, move, parameter, reads_amount, run, spend)
from runs.contributions import l06_queuine as q, l05_qtman as asp, l06_qtgal as gal
from runs.contributions import l06_tyr_queuine as tyr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation, check_owners

from .context import Context
from .profile import load_profile
from .queuine import (DONORS_UM, K_ACCEPTOR, K_DONOR, K_Q_UM, K_TRNA_UM, SPECIES,
                      exchange, glycosylation, transport_q)

# H and N are disjoint cohorts. The original pooled keys are derived
# readouts only. D and Y remain the original SC03 entities.
his_g = cell.stock(cytosol, "his_g34_trna", U)
his_q = cell.stock(cytosol, "his_q34_trna", U)
asn_g = cell.stock(cytosol, "asn_g34_trna", U)
asn_q = cell.stock(cytosol, "asn_q34_trna", U)
asp_hidden = cell.stock(cytosol, "asp_protected_g34_trna", U)
tyr_hidden = cell.stock(cytosol, "tyr_protected_g34_trna", U)
slc35f2 = cell.stock(cytosol, "surface_slc35f2", U)
retired = cell.stock(cytosol, "q_marks_lost_from_reference_cell", U)
G = (his_g, asn_g, asp.g, tyr.unmodified)
MOD = (his_q, asn_q, asp.q, gal.acceptor)
SUGAR = (asp.manq, gal.marked)
PROTECTED = (asp_hidden, tyr_hidden)
ACTIVE = (asp.active, gal.active)
DONOR = (asp.mannose, gal.galactose)
SPENT = (asp.gdp, gal.udp)


class HisAsnTotals(Component):
    source = "Read-only historical SC03 keys. Neither total owns an amount."
    gh: Stock = reads_amount(U)
    mh: Stock = reads_amount(U)
    ga: Stock = reads_amount(U)
    ma: Stock = reads_amount(U)
    his_asn_g34_trna = derive(gh + ga)
    his_asn_q34_trna = derive(mh + ma)


class QEntry(Component):
    source = ("Burtnyak et al. 2025 Fig 4B,C. See queuine.transport_q. "
              "SLC35F2 scales one part of the total. The identity of the "
              "residual route is unknown. External free q in nM is buffered.")
    carrier: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    dose_nm = parameter(0, nonnegative=True)
    capacity = parameter(0*U/T, nonnegative=True)
    reference = parameter(.025*U, within=(1e-9, 1000))
    residual = parameter(1, nonnegative=True)
    enter = flow(source=external("free_queuine_medium"), target=base,
                 rate=transport_q(dose_nm, capacity, carrier/reference, residual),
                 publish_total=True)


class CompetitiveTGT(Component):
    source = ("Q9BXR0:Q9H974 1:1 active human TGT. See queuine.exchange and "
              "calibration/hela/outputs/accessibility. A retained catalyst "
              "shares capacity among four tRNAs. Each exchange releases one guanine.")
    enzyme: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    guanine: Stock = reads_amount(U)
    gh: Stock = reads_amount(U)
    mh: Stock = reads_amount(U)
    ga: Stock = reads_amount(U)
    ma: Stock = reads_amount(U)
    gd: Stock = reads_amount(U)
    md: Stock = reads_amount(U)
    gy: Stock = reads_amount(U)
    my: Stock = reads_amount(U)
    turnover = parameter(0/T, nonnegative=True)
    wh = parameter(1, nonnegative=True)
    wa = parameter(1, nonnegative=True)
    wd = parameter(1, nonnegative=True)
    _h, _a, _d, _y = exchange(base, (gh, ga, gd, gy), enzyme, turnover,
                              (wh, wa, wd, 1.), K_Q_UM * U, K_TRNA_UM * U)
    his = cycle(rate=_h, per_cycle=[spend(1, base), move(1, gh, mh), form(1, guanine)],
                publish_extent=True)
    asn = cycle(rate=_a, per_cycle=[spend(1, base), move(1, ga, ma), form(1, guanine)],
                publish_extent=True)
    aspartate = cycle(rate=_d, per_cycle=[spend(1, base), move(1, gd, md), form(1, guanine)],
                      publish_extent=True)
    tyrosine = cycle(rate=_y, per_cycle=[spend(1, base), move(1, gy, my), form(1, guanine)],
                     publish_extent=True)


class Partition(Component):
    source = ("Reversible access to G34. A slow subpopulation is a fitted "
              "alternative to assay under-recovery, not a measured compartment. "
              "Replacement of unmodified carriers contributes to repartition.")
    available: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    exposure = parameter(1, within=(0, 1))
    turnover = parameter(0/T, nonnegative=True)
    expose = flow(source=protected, target=available, rate=turnover*exposure*protected)
    protect = flow(source=available, target=protected, rate=turnover*(1-exposure)*available)


class ReplaceMark(Component):
    source = ("Average-cell renewal. Count each modified tRNA retired or "
              "diluted once, matched by a new G34 tRNA of the same species. "
              "Retired amounts are cumulative bookkeeping, unavailable to TGT.")
    modified: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    turnover = parameter(0/T, nonnegative=True)
    renew = cycle(rate=turnover*modified, per_cycle=[move(1, modified, new), form(1, lost)],
                  publish_extent=True)


class TransferSugar(Component):
    source = ("Zhao et al. 2023, doi:10.1016/j.cell.2023.10.026. QTMAN "
              "uses GDP-Man with Asp and QTGAL uses UDP-Gal with Tyr. "
              "Finite donors here are expressed in µM for both, superseding "
              "the different local scales in l05_qtman and l06_qtgal.")
    active: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0/T, nonnegative=True)
    kr = parameter(1*U, within=(1.e-8, 1000))
    ks = parameter(1*U, within=(1.e-8, 1000))
    attach = cycle(rate=glycosylation(acceptor, donor, active, turnover, kr, ks),
                   per_cycle=[move(1, acceptor, product), move(1, donor, spent)], publish_extent=True)


class Unpair(Component):
    source = ("An excess loss of one subunit releases its surviving partner. "
              "Joint retirement uses the smaller intrinsic loss rate only.")
    complex: Stock = reads_amount(U)
    survivor: Stock = reads_amount(U)
    excess = parameter(0/T, nonnegative=True)
    release = flow(source=complex, target=survivor, rate=excess*complex, publish_total=True)


class Dilution(Component):
    source = "Loss from a per-cell amount as total culture biomass increases, independent of proteolysis."
    stock: Stock = reads_amount(U)
    growth = parameter(0/T, nonnegative=True)
    dilute = flow(source=stock, target=external("proliferating_population"),
                  rate=growth*stock, publish_total=True)


@dataclass(frozen=True)
class Projection:
    model: object
    start: dict
    parts: tuple
    entry: QEntry
    tgt: CompetitiveTGT
    sugars: tuple
    base_dilution: Dilution

    def execute(self, until_h=16., tolerance=1e-8):
        trial = run(self.model, label="HeLa pulse", start=self.start, until=until_h*T)
        result = trial.solved_by(accurate(tolerance)).execute()
        if result.status != "settled":
            raise ValueError(f"{result.status} {str(result.findings)[:1400]}")
        return result


def projection(dose_nm, initial=None, *, c=Context(), profile=None, decoder=True,
               activity=1., surface=1., residual=1., glyco=1., qtrt_supply=1.,
               donors=DONORS_UM, trna_loss=0.):
    """Matched HeLa pulse. Depleted starts for new doses must be supplied explicitly."""
    profile = profile or load_profile()
    p = profile.pulse
    if (p.law != "product" or p.ramp_h or p.export or tuple(p.acid_recovery) != (1., 1.)
            or tuple(p.accessible[:2]) != (1., 1.) or p.weights[3] != 1
            or p.kq != K_Q_UM or p.kr != K_TRNA_UM or p.trna_loss):
        raise ValueError("This native projection uses immediate uptake, product kinetics and true fractions")
    f0 = profile.starts[dose_nm] if initial is None else tuple(initial)
    if len(f0) != 6 or any(not 0 <= v <= 1 for v in f0):
        raise ValueError("Expected six initial fractions")
    if any(f0[i] > p.accessible[i] for i in range(4)) or any(f0[4+i] > f0[2+i] for i in (0, 1)):
        raise ValueError("Initial tRNA states are incompatible")
    if not 0 <= surface <= 1 or min(activity, residual, glyco, qtrt_supply, trna_loss) < 0:
        raise ValueError("Unphysical activity or abundance")
    if len(donors) != 2 or min(donors) < 0 or dose_nm < 0:
        raise ValueError("Require nonnegative donor amounts and dose")
    f1, f2, dimer = c.tgt()
    surface_reference = Context().amount("SLC35F2", profile.carrier_fraction)
    start = {q.queuine: 0*U, q.guanine: 0*U, q.qtrt1: f1*U, q.qtrt2: f2*U, q.tgt: dimer*U,
             q.engaged: .5*U, q.ready: 0*U, retired: 0*U}
    parts = []

    def dilute(stock):
        part = Dilution(stock=stock, growth=c.growth/T).named("dilute_"+stock.key.replace(".", "_"))
        parts.append(part)
        return part

    def protein(stock, gene, fraction=1., supply=1.):
        # Assembly takes from the same free subunits that synthesis supplies.
        # The supply is based on the total (bound plus free) target.
        if stock not in start:
            start[stock] = c.amount(gene, fraction)*U
        parts.extend([
            synthesis(stock, supply*c.supply(gene, fraction)*U/T,
                      source=f"{gene} effective synthesis, frozen HeLa abundance × (k_loss + growth)."),
            degradation(stock, c.intrinsic(gene)/T,
                        source=f"{gene} intrinsic loss from Zecha estimates or median fallback, h^-1."),
        ])
        dilute(stock)

    protein(q.qtrt1, "QTRT1", c.accessible_tgt, qtrt_supply)
    protein(q.qtrt2, "QTRT2", c.accessible_tgt, qtrt_supply)
    protein(slc35f2, "SLC35F2", profile.carrier_fraction*surface)
    k1, k2 = c.intrinsic("QTRT1"), c.intrinsic("QTRT2")
    parts.extend([
        q.TgtAssembly(catalytic=q.qtrt1, adaptor=q.qtrt2, active=q.tgt, pairing=c.pairing/(U*T)),
        degradation(q.tgt, min(k1,k2)/T, source="Retire both chains together at their common rate."),
        Unpair(complex=q.tgt, survivor=q.qtrt1 if k2 >= k1 else q.qtrt2, excess=abs(k2-k1)/T),
    ])
    dilute(q.tgt)
    base_dilution = dilute(q.queuine)
    entry = QEntry(carrier=slc35f2, base=q.queuine, dose_nm=float(dose_nm),
                   capacity=p.uptake_u_h*U/T, reference=surface_reference*U, residual=float(residual))
    tgt = CompetitiveTGT(enzyme=q.tgt, base=q.queuine, guanine=q.guanine,
                         gh=his_g, mh=his_q, ga=asn_g, ma=asn_q,
                         gd=asp.g, md=asp.q, gy=tyr.unmodified, my=gal.acceptor,
                         turnover=p.kcat_h*activity/T, wh=p.weights[0], wa=p.weights[1], wd=p.weights[2])
    parts += [entry, tgt, HisAsnTotals(gh=his_g, mh=his_q, ga=asn_g, ma=asn_q).named("cytosol")]
    renew = c.growth + trna_loss
    sugars = []
    for i, gene in enumerate(SPECIES):
        total = p.pools[i]
        a = p.accessible[i]
        tag = gene.lower()
        start[G[i]] = (a-f0[i])*total*U
        start[MOD[i]] = (f0[i] if i < 2 else f0[i+2])*total*U
        if i < 2:
            parts.append(ReplaceMark(modified=MOD[i], new=G[i], lost=retired,
                                     turnover=renew/T).named("renew_"+tag))
            continue
        j = i-2
        start[PROTECTED[j]] = (1.-a)*total*U
        start[SUGAR[j]] = (f0[i]-f0[i+2])*total*U
        parts.append(Partition(available=G[i], protected=PROTECTED[j], exposure=a,
                               turnover=(p.mixing_h+renew)/T).named("access_"+tag))
        for form_name, mark in (("q", MOD[i]), ("sugar", SUGAR[j])):
            for target_name, stock, fraction in (("open", G[i], a), ("closed", PROTECTED[j], 1-a)):
                parts.append(ReplaceMark(modified=mark, new=stock, lost=retired,
                                         turnover=(renew*fraction)/T).named(
                                             "renew_"+tag+"_"+form_name+"_"+target_name))
        protein(ACTIVE[j], ("QTMAN", "QTGAL")[j])
        start[DONOR[j]], start[SPENT[j]] = donors[j]*U, 0*U
        transfer = TransferSugar(active=ACTIVE[j], acceptor=MOD[i], product=SUGAR[j],
                                  donor=DONOR[j], spent=SPENT[j],
                                  kr=K_ACCEPTOR[j]*U, ks=K_DONOR[j]*U,
                                  turnover=profile.glyco_h[j]*glyco/T).named("sugar_"+tag)
        parts.append(transfer)
        sugars.append(transfer)
    if decoder:
        # The historical decoder is linear. Two instances draw from a
        # single reporter, as if reading the two derived aggregate keys.
        for i in (0, 1):
            parts.append(q.Decoding(engaged=q.engaged, unmodified=G[i], modified=MOD[i],
                                    ready=q.ready).named("decoding_"+SPECIES[i].lower()))
    # One high, nonbinding support ceiling per multiply drawn stock. The
    # biological constraint on exchange is the shared enzyme denominator.
    shared = [q.qtrt1, q.qtrt2, q.tgt, slc35f2, q.queuine, *ACTIVE, *G[2:], *MOD[2:], *SUGAR]
    if decoder:
        shared.append(q.engaged)
    for stock in shared:
        parts.append(q.Access(pool=stock, ceiling=1e4/T).named("use_"+stock.key.replace(".", "_")))
    check_owners(parts)
    inv = cell.describe()
    keys = {s.key for s in start}
    reduced = replace(inv, facts=tuple(f for f in inv.facts if f.key in keys))
    return Projection(compose(reduced, *parts), start, tuple(parts), entry, tgt, tuple(sugars), base_dilution)
