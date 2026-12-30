"""Command-line experiments with the connected HeLa projection."""

from argparse import ArgumentParser, ArgumentTypeError
from dataclasses import asdict, replace
import math
from pathlib import Path

import numpy as np

from .cell import Cell, CellConfig, Condition, GENES, NAMES, s
from .profile import load_profile
from . import lower, fuel, crowding, adaptation, q_oxygen, hypoxia, survival, glucose_transport
from .preparations import PREPARATIONS, CONVERSION, conversion
from . import shared, q_surface, qtrt, qtrt_rna
from .unified import Unified
from calibration.hela.measures import write, write_json


def positive(value):
    try:
        x = float(value)
    except ValueError:
        raise ArgumentTypeError("Expected a number") from None
    if not math.isfinite(x) or x <= 0.0:
        raise ArgumentTypeError("Expected a positive finite number")
    return x


def scale(value):
    gene, sep, raw = value.partition("=")
    try:
        x = float(raw)
    except ValueError:
        raise ArgumentTypeError("Use GENE=FACTOR, for example QTRT1=0") from None
    if not sep or not math.isfinite(x) or x < 0 or not gene:
        raise ArgumentTypeError("Use a gene symbol and nonnegative factor")
    return gene, x


def arguments(argv):
    p = ArgumentParser(
        description="Run an average proliferating HeLa cell in a specified medium.",
        epilog="These are projections under explicit assumptions. Measured q-dose starts are "
        "used only for the pulse scenario. Run calibration.hela to score the model.",
    )
    p.add_argument(
        "scenario",
        nargs="?",
        default="culture",
        choices=("culture", "pulse", "salvage", "withdrawal"),
        help="culture defaults to 10 nM q, pulse uses the measured Zhang start, "
        "salvage supplies Q, withdrawal restores glucose after 530 s",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Use the common multi-assay HeLa parameters. Explicit overrides still apply.",
    )
    p.add_argument(
        "--qtrt-delivery",
        choices=("direct", "boundless"),
        default="direct",
        help="Make both TGT subunits available on completion, or fold QTRT1 before pairing.",
    )
    p.add_argument(
        "--qtrt-folding-h",
        type=positive,
        help="QTRT1 folding rate per hour for --qtrt-delivery boundless (default 6).",
    )
    p.add_argument(
        "--qtrt-start",
        choices=("balanced", "empty"),
        default="balanced",
        help="Start QTRT1 folding at reference occupancy or with all initial chains mature.",
    )
    p.add_argument(
        "--qtrt-rna",
        choices=("direct", "span", "processed"),
        default="direct",
        help="Use direct QTRT1/2 mRNA arrival, span-dependent elongation or full RNA transit.",
    )
    p.add_argument(
        "--qtrt-rna-start",
        choices=("regulated", "reference"),
        default="regulated",
        help="Balance nuclear QTRT RNA at the common growth request or the unrestricted reference.",
    )
    p.add_argument(
        "--qtrt-speed-kb-min",
        type=positive,
        help="Nuclear RNA elongation speed in kb/min for QTRT1 and QTRT2 (default 1.5).",
    )
    p.add_argument(
        "--qtrt-processing-h",
        type=positive,
        help="Rate per hour for each non-elongation wait with --qtrt-rna processed (default 6).",
    )
    p.add_argument(
        "--hours", type=positive, help="Duration in hours. For withdrawal includes restoration."
    )
    p.add_argument(
        "--step", type=positive, help="Sample interval in hours. Solver steps remain adaptive."
    )
    p.add_argument("--q-nm", type=float, help="Extracellular free queuine at time zero, nM")
    p.add_argument("--Q-nm", type=float, help="Extracellular queuosine nucleoside at time zero, nM")
    p.add_argument(
        "--adaptive",
        action="store_true",
        help="Combine --responsive, --storage-response and --pfk-effectors with slow demand and glycolytic reserve",
    )
    p.add_argument(
        "--survival",
        choices=("stain", "late_loss", "clear_fit", "linear_fit"),
        help="Optional PI-positive event model. Implies --adaptive. Use --batch for a finite medium.",
    )
    p.add_argument(
        "--q-respiration",
        choices=("fraction", "capacity", "total"),
        help="Exploratory Hayes q-dependent oxygen coupling. Implies --adaptive.",
    )
    p.add_argument(
        "--net-growth-h",
        type=float,
        help="Fed log live-count slope per hour. Add only the assumed basal loss to request gross synthesis.",
    )
    p.add_argument(
        "--growth-fraction",
        type=float,
        help="Fraction of reference growth requested before ATP or crowding limits (0 to 1)",
    )
    p.add_argument(
        "--dose-every-h",
        type=positive,
        help="Add the starting q and Q doses again at this interval, in hours",
    )
    p.add_argument(
        "--feed-every-h",
        type=positive,
        help="Renew the four carbon solutes at this interval while retaining q and Q",
    )
    p.add_argument(
        "--block-synthase-at-h",
        type=positive,
        help="Set ATP synthase activity to zero after this many hours. Implies --fuel",
    )
    p.add_argument("--genotype", choices=("WT", "QNG1_KO", "QTRT1_KO", "SLC35F2_KO"), default="WT")
    p.add_argument("--cells", type=positive, help="Starting cells per well, overrides preparation")
    p.add_argument(
        "--preparation",
        choices=tuple(PREPARATIONS),
        help="q and Q delivery assumptions. Default pulse for the Zhang experiment and reference otherwise. "
        "Early and late use separate preparation-specific estimates.",
    )
    p.add_argument("--volume-ml", type=positive, default=2.0, help="Extracellular volume in mL")
    p.add_argument(
        "--glucose-support",
        choices=tuple(glucose_transport.SUPPORT),
        help="Limit the biosynthetic request by surface glucose-carrier occupancy. Growth uses the nominal 5 versus 25 mM response.",
    )
    p.add_argument(
        "--glucose-transport",
        choices=tuple(glucose_transport.CASES),
        help="Replace the net-entry approximation by reversible HeLa GLUT transport. Measured uses absolute activity, matched preserves net reference flux.",
    )
    p.add_argument(
        "--glucose-mm", type=float, default=10.0, help="Glucose, mM. Level on return in withdrawal"
    )
    p.add_argument(
        "--fuel", action="store_true", help="Include glutamine, active ANT and ATP synthase"
    )
    p.add_argument(
        "--glutamine-mm", type=float, help="Initial extracellular glutamine in mM (2 with --fuel)"
    )
    p.add_argument(
        "--gls-capacity",
        choices=("extract", "gac", "kga", "high"),
        help="Use HeLa homogenate activity, copy-based GAC/KGA, or high-copy GAC",
    )
    p.add_argument(
        "--feedback", type=float, help="Exponent for ATP-dependent demand response (implies --fuel)"
    )
    p.add_argument(
        "--oxygen-mm", type=float, help="Buffered oxygen, mM. Default 0.2 or 0.2/21 with --hypoxia"
    )
    p.add_argument(
        "--hypoxia",
        choices=("full", "glycolysis", "half", "onset", "hif", "entry"),
        help="1%% O2 switch with GSE186370 RNA-driven synthesis. Implies --fuel.",
    )
    p.add_argument("--lactate-mm", type=float, default=0.0, help="Extracellular lactate, mM")
    p.add_argument("--pyruvate-mm", type=float, default=0.0, help="Extracellular pyruvate, mM")
    p.add_argument(
        "--batch", action="store_true", help="Use finite glucose, lactate and pyruvate medium"
    )
    p.add_argument(
        "--trna-loss-h",
        type=float,
        help="Intrinsic first-order tRNA turnover per hour. Set zero for the short-pulse fit.",
    )
    p.add_argument(
        "--activity",
        type=scale,
        action="append",
        default=[],
        metavar="GENE=FACTOR",
        help="Change catalytic capacity while retaining enzyme. Repeat for more targets.",
    )
    p.add_argument(
        "--loading",
        type=scale,
        action="append",
        default=[],
        metavar="GENE=FACTOR",
        help="Change initiation on one mRNA cohort, allowing runoff.",
    )
    p.add_argument(
        "--transcription", type=scale, action="append", default=[], metavar="GENE=FACTOR"
    )
    p.add_argument(
        "--decay",
        type=scale,
        action="append",
        default=[],
        metavar="GENE=FACTOR",
        help="Scale the intrinsic degradation of an mRNA cohort",
    )
    p.add_argument(
        "--transcription-scale",
        type=float,
        default=1.0,
        help="Relative production of all modeled cytosolic mRNAs",
    )
    p.add_argument("--initiation", type=float, default=1.0, help="Relative global initiation rate")
    p.add_argument(
        "--elongation", type=positive, help="Reference elongation speed, amino acids per second"
    )
    p.add_argument(
        "--decoding", choices=("neutral", "historical", "sensitive", "eight", "empirical")
    )
    p.add_argument(
        "--lower",
        action="store_true",
        help="Track 1,3-BPG and phosphoglycerates with reversible GAPDH, PGK and PK kinetics",
    )
    p.add_argument(
        "--mito-turnover",
        action="store_true",
        help="Use the mitochondrial-fraction turnover scenario for explicitly delivered proteins. Implies --fuel.",
    )
    p.add_argument(
        "--template-prior",
        choices=("original", "focused", "global"),
        help="Estimate mRNA copies with a fixed total and a protein packing limit.",
    )
    p.add_argument(
        "--responsive",
        action="store_true",
        help="Use high initial adenylates, glutamine and ATP-dependent demand",
    )
    p.add_argument(
        "--carrying-ratio",
        type=positive,
        help="Slow growth as cell number approaches this multiple of the inoculum",
    )
    p.add_argument(
        "--storage-response",
        action="store_true",
        help="Revised PGK capacity and upstream storage (implies --lower)",
    )
    p.add_argument(
        "--pfk-effectors",
        action="store_true",
        help="Apply the human PFKP substrate and nucleotide response",
    )
    p.add_argument(
        "--gln-calibration-mm",
        type=positive,
        help="Reference bath mM for net glutamine uptake. Historical 2, Wako stock 4.",
    )
    p.add_argument("--glycogen-pg", type=float, help="Initial glycogen pg/cell")
    p.add_argument(
        "--protein-pg",
        type=positive,
        default=250.0,
        help="Reference protein pg/cell at fixed volume",
    )
    p.add_argument(
        "--cytosol-pl",
        type=positive,
        default=0.94,
        help="Effective cytosol pL for molecular conversion",
    )
    p.add_argument(
        "--q-conversion",
        choices=CONVERSION,
        help="Transfer the 24 h QNG1-KO phosphorylation and return parameters or either part",
    )
    p.add_argument(
        "--q-surface",
        choices=q_surface.OPTIONS,
        help="Apply a carrier activity or surface redistribution scenario to q and Q",
    )
    p.add_argument("--q-export", type=float, help="Free-base exit before optional partition, per h")
    p.add_argument(
        "--q-unrecovered-fraction",
        type=float,
        help="Share of free-base exit assigned to unobserved material, between 0 and 1",
    )
    p.add_argument(
        "--output", type=Path, help="New or existing output directory for CSV and run metadata"
    )
    p.add_argument(
        "--stocks", action="store_true", help="Also save mapped SC03 amounts at each time"
    )
    p.add_argument("--unified", nargs="?", const="all", choices=("redox", "pathways", "all"),
                   help="Use the shared HeLa cell with selected delivery and reaction families.")
    p.add_argument("--allocation-only", action="store_true",
                   help="Name the same proteins and use the earlier chemistry.")
    p.add_argument("--all-genes", action="store_true",
                   help="Include all expression cohorts in the wide trajectory table.")
    p.add_argument("--holo-nm", type=float, default=0.0, help="Initial holo-transferrin, nM")
    p.add_argument("--egf-ng-ml", type=float, default=0.0, help="EGF stimulus, ng/mL")
    p.add_argument("--ip3-um", type=float, default=0.0, help="Clamped IP3 signal, µM")
    p.add_argument("--udp-gal-um", type=float, help="Initial UDP-galactose, cytosolic µM")
    p.add_argument("--list-targets", action="store_true", help="Show named targets and exit")
    a = p.parse_args(argv)
    if a.unified:
        a.shared = True
    elif a.allocation_only:
        p.error("--allocation-only requires --unified")
    if (a.egf_ng_ml or a.ip3_um or a.holo_nm or a.udp_gal_um is not None) and a.unified not in ("pathways", "all"):
        p.error("Transferrin, EGF, IP3 and UDP-galactose require --unified pathways or all")
    if a.shared:
        a.preparation = a.preparation or "common"
        a.mito_turnover = True
        a.survival = a.survival or "stain"
    if a.oxygen_mm is None:
        a.oxygen_mm = hypoxia.BATH if a.hypoxia else 0.2
    if a.hypoxia or a.mito_turnover:
        a.fuel = True
    if a.q_respiration or a.survival:
        a.adaptive = True
    if a.adaptive:
        a.responsive = a.storage_response = a.pfk_effectors = True
    if a.feed_every_h:
        a.batch = True
    a.fuel = (
        a.fuel
        or a.responsive
        or a.block_synthase_at_h is not None
        or a.glutamine_mm is not None
        or a.feedback is not None
        or a.gls_capacity is not None
        or a.gln_calibration_mm is not None
    )
    if a.list_targets:
        if a.unified:
            print("Unified proteins:", " ".join(g for g, _ in Unified(a.unified).extras()))
        print("Extra targets with --fuel:", " ".join(fuel.NEW))
        print("Enzyme activity:", " ".join((*GENES, "kinase")))
        print("Transcription, mRNA decay and loading:", " ".join(NAMES))
        return None
    if a.stocks and not a.output:
        p.error("--stocks requires --output")
    if a.qtrt_delivery == "direct" and (a.qtrt_folding_h is not None or a.qtrt_start != "balanced"):
        p.error("Folding rate and initial occupancy require --qtrt-delivery boundless")
    if a.qtrt_rna == "direct" and (
        a.qtrt_speed_kb_min is not None or a.qtrt_rna_start != "regulated"
    ):
        p.error("Specify --qtrt-rna span or processed to change nuclear RNA settings")
    if a.qtrt_processing_h is not None and a.qtrt_rna != "processed":
        p.error("--qtrt-processing-h needs --qtrt-rna processed")
    if a.net_growth_h is not None and a.growth_fraction is not None:
        p.error("Specify either net growth or gross growth fraction")
    if a.growth_fraction is not None and not 0.0 <= a.growth_fraction <= 1.0:
        p.error("Growth fraction should lie between zero and one")
    if a.block_synthase_at_h and "ATP5F1A" in dict(a.activity):
        p.error("Set either a constant ATP5F1A intervention or its block time")
    if a.scenario == "withdrawal" and (a.dose_every_h or a.block_synthase_at_h):
        p.error("Use culture or the Python API for multiple interventions")
    if a.scenario == "withdrawal" and a.batch:
        p.error("The flow-switch experiment requires perfusion. Omit --batch.")
    if a.cytosol_pl > CellConfig().energy.cell_pl:
        p.error("Cytosolic volume cannot exceed this preparation's whole-cell volume")
    if a.scenario == "pulse" and ((a.q_nm is not None and a.q_nm not in (10.0, 1000.0)) or a.Q_nm):
        p.error("Measured pulse starts are available only for q at 10 or 1000 nM, with no Q")
    if a.step and (a.hours or 48.0) / a.step > 100000:
        p.error("Use at most 100,000 sampling intervals or select a shorter duration.")
    return a


def setup(a):
    pulse = a.scenario == "pulse"
    duration = (
        a.hours
        or {"culture": 48.0, "pulse": 16.0, "salvage": 24.0, "withdrawal": 1130.0 / 3600.0}[
            a.scenario
        ]
    )
    q = a.q_nm if a.q_nm is not None else (0.0 if a.scenario in ("salvage", "withdrawal") else 10.0)
    Q = a.Q_nm if a.Q_nm is not None else (250.0 if a.scenario == "salvage" else 0.0)
    preparation = PREPARATIONS[a.preparation or ("pulse" if pulse else "reference")]
    well = s.Exposure(
        base_nm=q,
        nucleoside_nm=Q,
        genotype=a.genotype,
        initial_cells=a.cells or preparation.initial_cells,
        medium_ml=a.volume_ml,
        c=s.Context(size_scale=a.protein_pg / 250.0, cytosol_pl=a.cytosol_pl),
    )
    cfg = CellConfig(well=well, finite_glucose=a.batch, finite_organic_acids=a.batch)
    if a.shared:
        cfg = shared.configure(cfg)
    if a.qtrt_delivery == "boundless":
        cfg = replace(
            cfg,
            qtrt_delivery=qtrt.QtrtDelivery(
                a.qtrt_folding_h or qtrt.BOUNDLESS_FOLDING_H, a.qtrt_start
            ),
        )
    if a.qtrt_rna != "direct":
        cfg = replace(
            cfg,
            qtrt_rna=qtrt_rna.QtrtRNA(
                a.qtrt_rna, a.qtrt_speed_kb_min or 1.5, a.qtrt_rna_start,
                processing_h=a.qtrt_processing_h or qtrt_rna.PROCESSING_H,
            ),
        )
    cfg = preparation.configure(cfg, cells=a.cells)
    if a.fuel:
        cfg = replace(
            cfg,
            fuel=fuel.Parameters(
                capacity=a.gls_capacity or "extract",
                finite=a.batch,
                feedback=a.feedback or 0.0,
                uptake_reference_mM=a.gln_calibration_mm or 2.0,
            ),
        )
    if a.glucose_support:
        cfg = replace(cfg, glucose_support=glucose_transport.SUPPORT[a.glucose_support])
    if a.glucose_transport:
        cfg = replace(cfg, glucose_carrier=glucose_transport.CASES[a.glucose_transport])
    if a.responsive:
        cfg = fuel.responsive(cfg)
        if a.feedback is not None:
            cfg = replace(cfg, fuel=replace(cfg.fuel, feedback=a.feedback))
    if a.adaptive:
        cfg = replace(cfg, adaptation=adaptation.Parameters())
    if a.q_respiration:
        cfg = replace(
            cfg,
            q_respiration=q_oxygen.Parameters(
                scale_capacity=a.q_respiration != "fraction", use_total=a.q_respiration == "total"
            ),
        )
    if a.survival:
        cfg = replace(cfg, survival=survival.calibrated(a.survival))
    if a.net_growth_h is not None:
        cfg = replace(
            cfg,
            growth_limit=crowding.Limit.from_net(
                a.net_growth_h, cfg.well.c.growth, cfg.survival, carrying_ratio=a.carrying_ratio
            ),
        )
    elif a.carrying_ratio is not None or a.growth_fraction is not None:
        gate = cfg.growth_limit or crowding.Limit()
        if a.carrying_ratio is not None:
            gate = replace(gate, carrying_ratio=a.carrying_ratio)
        if a.growth_fraction is not None:
            gate = replace(gate, basal_fraction=a.growth_fraction)
        cfg = replace(cfg, growth_limit=gate)
    if a.lower:
        cfg = replace(cfg, lower_path=lower.Parameters())
    if a.storage_response:
        cfg = lower.storage_response(cfg, effectors=a.pfk_effectors)
    elif a.pfk_effectors:
        cfg = replace(cfg, metabolism=replace(cfg.metabolism, pfkp_response=1.0))
    if pulse:
        cfg = replace(cfg, start_fractions=load_profile().starts[int(q)])
    if a.trna_loss_h is not None:
        cfg = replace(cfg, kinetics=replace(cfg.kinetics, trna_loss_h=a.trna_loss_h))
    if a.q_conversion:
        cfg = conversion(cfg, a.q_conversion)
    if a.q_surface:
        cfg = q_surface.apply(cfg, a.q_surface)
    if a.q_export is not None:
        cfg = replace(cfg, kinetics=replace(cfg.kinetics, q_export_h=a.q_export))
    if a.q_unrecovered_fraction is not None:
        cfg = replace(cfg, kinetics=cfg.kinetics.partition_exit(a.q_unrecovered_fraction))
    if a.glycogen_pg is not None:
        cfg = replace(cfg, metabolism=replace(cfg.metabolism, initial_glycogen_pg=a.glycogen_pg))
    cfg = replace(
        cfg,
        translation=replace(
            cfg.translation,
            template_prior=a.template_prior or cfg.translation.template_prior,
            mitochondrial_turnover=a.mito_turnover,
            decoding=a.decoding or cfg.translation.decoding,
            speed_aa_s=a.elongation or cfg.translation.speed_aa_s,
        ),
    )
    if a.unified:
        bundle = Unified(a.unified, chemistry=not a.allocation_only)
        cfg = replace(cfg, unified=replace(
            bundle, iron=replace(bundle.iron, initial_holo_nM=a.holo_nm),
            sugar=replace(bundle.sugar, initial_udp_gal_u=a.udp_gal_um),
        ))
    cond = Condition(
        egf_ng_ml=a.egf_ng_ml,
        ip3_uM=a.ip3_um,
        glucose_mM=a.glucose_mm,
        glutamine_mM=a.glutamine_mm if a.glutamine_mm is not None else 2.0,
        oxygen_mM=a.oxygen_mm,
        lactate_mM=a.lactate_mm,
        pyruvate_mM=a.pyruvate_mm,
        activity=tuple(a.activity),
        transcription=tuple(a.transcription),
        decay=tuple(a.decay),
        transcription_scale=a.transcription_scale,
        initiation=a.initiation,
        loading=tuple(a.loading),
    )
    if a.step:
        times = np.arange(0.0, duration, a.step)
    elif a.scenario == "withdrawal":
        times = np.arange(0.0, duration, 5.0 / 3600.0)
    else:
        times = np.array(
            [
                0.0,
                1.0 / 60.0,
                0.25,
                0.5,
                1.0,
                1.5,
                2.0,
                3.0,
                4.0,
                6.0,
                8.0,
                12.0,
                16.0,
                24.0,
                36.0,
                48.0,
                72.0,
            ]
        )
    cell = Cell(cfg)
    if a.hypoxia in ("hif", "entry"):
        cond = hypoxia.feedback(
            cell,
            cond,
            targets=hypoxia.UPPER if a.hypoxia == "entry" else hypoxia.GLYCOLYSIS,
            delay_h=hypoxia.ONSET_H,
        )
    elif a.hypoxia:
        cond = hypoxia.response(
            cell,
            cond,
            targets=hypoxia.GLYCOLYSIS if a.hypoxia == "glycolysis" else None,
            power=0.5 if a.hypoxia == "half" else 1.0,
            tau=hypoxia.ONSET_H if a.hypoxia == "onset" else 0.0,
        )
    return cell, cond, np.r_[times[times < duration - 1.0e-12], duration]


def simulate(a):
    cell, cond, times = setup(a)
    if a.scenario == "withdrawal":
        event = 530.0 / 3600.0
        before = replace(cond, glucose_mM=0.0)
        tr = cell.integrate(
            np.r_[times[times < event - 1.0e-12], event] if times[-1] > event else times, before
        )
        traces = [tr]
        if times[-1] > event:
            traces.append(tr.continue_with(times[times > event + 1.0e-12], cond))
    else:
        events = {}
        stop = times[-1]

        def add(t, kind):
            key = round(float(t), 10)
            if 0.0 < key < stop - 1.0e-10:
                events.setdefault(key, set()).add(kind)

        for interval, kind in ((a.feed_every_h, "carbon"), (a.dose_every_h, "dose")):
            if interval:
                if stop / interval > 10000:
                    raise ValueError("Choose fewer medium interventions or a shorter duration")
                for i in range(1, math.ceil(stop / interval)):
                    add(i * interval, kind)
        if a.block_synthase_at_h is not None:
            if a.block_synthase_at_h >= stop:
                raise ValueError("Synthase block must precede the last observation")
            add(a.block_synthase_at_h, "block")
        traces = []
        left = -1.0
        before = set()
        for end in [*sorted(events), stop]:
            # At a jump, record the state immediately before dosing.
            sample = np.r_[times[(times > left + 1.0e-10) & (times < end - 1.0e-10)], end]
            if not traces:
                traces.append(cell.integrate(sample, cond))
            else:
                if "block" in before:
                    cond = replace(cond, activity=(*cond.activity, ("ATP5F1A", 0.0)))
                traces.append(
                    traces[-1].continue_with(
                        sample,
                        cond,
                        renew_carbon="carbon" in before,
                        add_q_nM=cell.well.base_nm if "dose" in before else 0.0,
                        add_Q_nM=cell.well.nucleoside_nm if "dose" in before else 0.0,
                    )
                )
            before = events.get(end, set())
            left = end
    return traces


def main(argv=None):
    a = arguments(argv)
    if not a:
        return
    try:
        traces = simulate(a)
    except (ValueError, ArithmeticError, RuntimeError) as err:
        raise SystemExit(f"Scenario could not run. {err}") from err
    cell = traces[0].cell
    genes = cell.program.genes if a.all_genes else None
    rows = [r for tr in traces for r in tr.rows(genes=genes)]
    if cell.config.unified:
        print(f"{len(cell.program.genes):,} named proteins | {cell.size:,} states | "
              f"{sum(tr.rhs_calls for tr in traces):,} RHS calls | "
              f"{sum(tr.jacobians for tr in traces)} Jacobians | "
              f"{sum(tr.factorizations for tr in traces)} factorizations | "
              f"{sum(tr.seconds for tr in traces):.2f} s integration")
    print(
        "HeLa projection  |  " + a.scenario + "  |  " + a.genotype + "  |  conditional simulation"
    )
    print("  hours      cells   His-Q   Asn-Q   glycogen pg   ATP fmol*    M aa/s   growth /h")
    for i in np.unique(np.linspace(0, len(rows) - 1, min(12, len(rows))).round().astype(int)):
        r = rows[i]
        print(
            f"{r['time_h']:7.4f} {r['cells']:10.0f} {r['fraction_His']:7.3f} {r['fraction_Asn']:7.3f}"
            f" {r['glycogen_pg']:13.3f} {r['cyt_atp_fmol'] + r['matrix_atp_fmol']:11.4g}"
            f" {r['translation_aa_s'] / 1.0e6:9.3g} {r['growth_h']:11.5f}"
        )
    print(
        "* ATP per cell in the modeled compartments. M aa/s is million residues per cell per second."
    )
    if a.survival:
        print(
            "Cells are live counts. Growth is gross. Endpoint PI-positive fraction "
            f"{rows[-1]['PI_fraction']:.4f} of retained events. Net count rate "
            f"{rows[-1]['net_count_rate_h']:.5f} /h."
        )
    if a.output:
        d = a.output
        write(d / "trajectory.csv", rows)
        if cell.coupling is not None:
            from .cohort_export import export

            export(d / "cohorts.csv.gz", traces)
        write_json(
            d / "scenario.json",
            dict(
                experiment=a.scenario,
                shared_base=a.shared,
                preparation=a.preparation or ("pulse" if a.scenario == "pulse" else "reference"),
                parameters=asdict(cell.config),
                intervals=[
                    dict(
                        until_h=float(tr.times[-1]),
                        inputs=asdict(tr.inputs.condition),
                        medium_reference_pmol=asdict(tr.inputs.history),
                        solver_evaluations=tr.evaluations,
                        rhs_calls=tr.rhs_calls,
                        jacobians=tr.jacobians,
                        factorizations=tr.factorizations,
                        seconds=tr.seconds,
                    )
                    for tr in traces
                ],
                solver="SciPy solve_ivp BDF, rtol 2e-7, atol 2e-10. Observation times in hours.",
                jumps="Event timestamps report the pre-intervention state. Subsequent samples use the new medium or activities.",
                amount_unit_amol=cell.context.cytosol_pl,
                scope="Selected SC03 mechanisms with continuous mean-cell populations. "
                + (
                    "Optional PI-linked loss. Active cells alone consume medium. "
                    "Removed material is inert. Recovery is conditional."
                    if a.survival
                    else "Cell losses are off. Depletion can slow or arrest proliferation."
                ),
            ),
        )
        if a.stocks:
            from cellmodel import U

            write(
                d / "stocks.csv",
                (
                    dict(
                        time_h=t, **{k.key: float((v / U).value) for k, v in tr.amounts(i).items()}
                    )
                    for tr in traces
                    for i, t in enumerate(tr.times)
                ),
            )
        print("Saved", d.resolve())


if __name__ == "__main__":
    main()
