"""Run complete Human-GEM with the shared HeLa cell, entirely offline."""

import os

for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

from argparse import ArgumentParser
from pathlib import Path

from runs.hela.cell import Condition

from .adapter import Adapter, shared_cell
from .culture import Culture, advance
from .genome_input import LIPIDS
from .kinetics import SCENARIOS
from .material import Policy, medium
from .network import BATH
from .report import coarse, matched, record


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--protocol", choices=("matched", "batch"), default="matched")
    parser.add_argument("--interval", type=float, default=2.0, help="LP routing interval, hours")
    parser.add_argument("--rtol", type=float, default=2e-7)
    parser.add_argument("--cells", type=float)
    parser.add_argument("--volume-ml", type=float)
    parser.add_argument(
        "--projection-only",
        dest="genome",
        default=None,
        action="store_false",
        help="kinetic projection control without the full sparse allocation",
    )
    parser.add_argument(
        "--no-ecmodel",
        dest="ecmodel",
        default=None,
        action="store_false",
        help="use the assumed kcat for additional enzyme rows",
    )
    parser.add_argument("--unassigned-enzymes", type=float)
    parser.add_argument(
        "--allow-charge-residuals",
        action="store_true",
        default=None,
        help="diagnostic only, allow unpaired source redox half-reactions",
    )
    parser.add_argument("--lipid-profile", choices=tuple(LIPIDS))
    parser.add_argument(
        "--release-glycan-rules",
        action="store_true",
        default=None,
        help="leave all three upstream mannosyltransferase ORs available",
    )
    parser.add_argument(
        "--enzyme-fractions",
        metavar="SYMBOL=FRACTION,...",
        help="multiply active enzyme amounts outside the kinetic and host panels",
    )
    parser.add_argument(
        "--raw-glycan-kcat",
        dest="glycan_assay",
        action="store_false",
        default=None,
        help="retain the ecHumanGEM estimates for nucleotide sugars and mannose transfer",
    )
    parser.add_argument("--unspecified-kcat", type=float)
    parser.add_argument("--glycan-occupancy", type=float)
    parser.add_argument("--dpm-pair", type=float, help="relative DPM1/DPM3 activity without DPM2")
    parser.add_argument("--extra-glycans-per-aa", type=float)
    parser.add_argument("--membrane-complement", type=float)
    parser.add_argument("--coenzyme-scale", type=float)
    parser.add_argument("--fluid-pl-h", type=float, help="retained fluid pL per cell per hour")
    parser.add_argument("--albumin-capture", type=float, help="fraction delivered to lysosomes")
    parser.add_argument(
        "--lysosomal-protons-s", type=float, help="maximum lysosomal H+ exit per cell per second"
    )
    parser.add_argument(
        "--albumin-half-h", type=float, help="lysosomal processing half-time in hours"
    )
    parser.add_argument("--recycling", type=float)
    parser.add_argument(
        "--induced-loss-h", type=float, help="extra long-lived turnover at low leucine, per hour"
    )
    parser.add_argument(
        "--induction-half-h", type=float, help="autophagy activity response half-time, hours"
    )
    parser.add_argument(
        "--atg7-activity",
        type=float,
        help="active fraction for extra starvation-dependent clearance",
    )
    parser.add_argument(
        "--bulk-atp-per-bond", type=float, help="ATP proxy per extra endogenous cleavage"
    )
    parser.add_argument(
        "--proteasome-fraction", type=float, help="cytosolic loss routed to the 26S"
    )
    parser.add_argument(
        "--proteasome-activity", type=float, help="fraction of maximal active 19S ends"
    )
    parser.add_argument(
        "--uba1-activity",
        type=float,
        help="fraction of assigned ubiquitin activation capacity",
    )
    parser.add_argument("--kinetics", choices=SCENARIOS)
    parser.add_argument("--rna-recycling", type=float)
    parser.add_argument("--formate-share", type=float)
    parser.add_argument("--nucleotide-activity", type=float, help="RPIA catalytic fraction")
    parser.add_argument(
        "--nonoxidative-share",
        type=float,
        help="preferred nonoxidative ribose fraction",
    )
    parser.add_argument("--tkt-activity", type=float, help="TKT catalytic activity multiplier")
    parser.add_argument("--membrane-activity", type=float, help="choline kinase catalytic fraction")
    parser.add_argument(
        "--lipogenesis",
        type=float,
        help="locally synthesized fraction of expansion acyl chains",
    )
    parser.add_argument(
        "--fasn-activity", type=float, help="fatty acid synthase activity multiplier"
    )
    parser.add_argument("--gsh-fmol", type=float, help="initial glutathione per reference cell")
    parser.add_argument(
        "--gsh-efflux-h", type=float, help="fractional loss of glutathione per hour"
    )
    parser.add_argument(
        "--gcl-activity",
        type=float,
        help="glutamate cysteine ligase activity multiplier",
    )
    parser.add_argument(
        "--glul-activity", type=float, help="glutamine synthetase activity multiplier"
    )
    parser.add_argument(
        "--nnt-activity", type=float, help="matrix transhydrogenase catalytic fraction"
    )
    parser.add_argument("--pc-source", choices=("cell", "protein", "geometry"))
    parser.add_argument("--pc-loss-h", type=float, help="net phospholipid turnover per hour")
    parser.add_argument(
        "--reserve-scale",
        type=float,
        help="starting soluble precursor stock multiplier",
    )
    parser.add_argument(
        "--additional-donors",
        action="store_true",
        default=None,
        help="allow exploratory alanine, asparagine and proline exchange",
    )
    parser.add_argument("--selection", choices=("economy", "spare_gln"))
    parser.add_argument(
        "--fixed-carriers",
        dest="parallel_carriers",
        action="store_false",
        default=None,
        help="freeze LAT1 and LAT3 shares until the next planning boundary",
    )
    parser.add_argument("--asct-activity", type=float, help="ASCT2 activity multiplier")
    parser.add_argument("--lars-assay", choices=("rapid", "slow"))
    parser.add_argument("--lars-activity", type=float, help="LARS1 competent fraction multiplier")
    parser.add_argument("--synthetase-activity", type=float, help="all cytosolic aaRS activities")
    parser.add_argument("--lat-activity", type=float)
    parser.add_argument("--pool-source", choices=("low", "s3"))
    parser.add_argument("--detail", action="store_true", help="full material ledger at each sample")
    parser.add_argument("--no-ranges", action="store_true", help="skip optional flux variability")
    batch = parser.add_argument_group("batch only")
    batch.add_argument("--hours", type=float, help="duration in hours, default 24")
    batch.add_argument(
        "--restart", type=Path, help="accepted culture JSON, with its own policy/well"
    )
    batch.add_argument("--renew", action="store_true", help="replace medium at the restart")
    batch.add_argument("--glucose-mm", type=float)
    batch.add_argument("--oxygen-mm", type=float, help="externally held oxygen concentration")
    batch.add_argument("--pyruvate-mm", type=float)
    batch.add_argument("--lactate-mm", type=float)
    batch.add_argument("--glutamine-mm", type=float)
    batch.add_argument("--medium", choices=("dmem", "f12"))
    batch.add_argument(
        "--set",
        action="append",
        metavar="NUTRIENT=MM",
        help="e.g. --set L=0 --set CySS=0.2 --set Cho=0.0286",
    )
    v = parser.parse_args()
    fields = (
        "genome",
        "ecmodel",
        "allow_charge_residuals",
        "lipid_profile",
        "release_glycan_rules",
        "enzyme_fractions",
        "glycan_assay",
        "unassigned_enzymes",
        "unspecified_kcat",
        "glycan_occupancy",
        "dpm_pair",
        "extra_glycans_per_aa",
        "membrane_complement",
        "coenzyme_scale",
        "fluid_pl_h",
        "albumin_capture",
        "lysosomal_protons_s",
        "albumin_half_h",
        "recycling",
        "induced_loss_h",
        "induction_half_h",
        "atg7_activity",
        "bulk_atp_per_bond",
        "selection",
        "lat_activity",
        "asct_activity",
        "pool_source",
        "kinetics",
        "proteasome_fraction",
        "proteasome_activity",
        "uba1_activity",
        "rna_recycling",
        "formate_share",
        "nucleotide_activity",
        "nonoxidative_share",
        "tkt_activity",
        "membrane_activity",
        "additional_donors",
        "parallel_carriers",
        "pc_source",
        "pc_loss_h",
        "reserve_scale",
        "nnt_activity",
        "lipogenesis",
        "fasn_activity",
        "gsh_fmol",
        "gsh_efflux_h",
        "gcl_activity",
        "lars_assay",
        "lars_activity",
        "synthetase_activity",
        "glul_activity",
    )
    config = {k: getattr(v, k) for k in fields if getattr(v, k) is not None}
    options = dict(interval=v.interval, rtol=v.rtol, ranges=not v.no_ranges)
    well = dict(
        cells=v.cells if v.cells is not None else 50000.0,
        volume_ml=v.volume_ml if v.volume_ml is not None else 5 / 3,
    )
    custom = any(
        x is not None
        for x in (
            v.glucose_mm,
            v.glutamine_mm,
            v.lactate_mm,
            v.pyruvate_mm,
            v.oxygen_mm,
            v.set,
            v.medium,
        )
    )
    if v.protocol == "matched":
        if custom or v.renew or v.restart or v.hours is not None:
            parser.error("Use --protocol batch for custom feeds, restarts or duration")
        summary = matched(
            v.output,
            policy=Policy(**config),
            detail=v.detail,
            report=lambda msg: print(msg, flush=True),
            **options,
            **well,
        )
    else:
        if v.restart and (config or v.cells is not None or v.volume_ml is not None):
            parser.error("Restart reads the policy, initial culture and volume from its checkpoint")
        if v.restart and custom and not v.renew:
            parser.error("Use --renew to change the bath on restart")
        if v.renew and not v.restart:
            parser.error("--renew applies to a restart")
        if v.restart:
            a, start = Culture.load(v.restart)
        else:
            a = Adapter(shared_cell(**well), Policy(**config))
        if not v.restart or v.renew:
            overrides = {}
            for pair in v.set or ():
                k, eq, val = pair.partition("=")
                if k not in BATH or not eq or k in overrides:
                    parser.error(f"Use one NAME=mM per solute among {', '.join(BATH)}")
                overrides[k] = float(val)
            bath = medium(v.medium or "dmem", **overrides)
            glc, gln, pyr = (17.50556, 2.5, 0.5) if v.medium == "f12" else (5.0, 2.0, 0.0)
            cond = Condition(
                glucose_mM=glc if v.glucose_mm is None else v.glucose_mm,
                glutamine_mM=gln if v.glutamine_mm is None else v.glutamine_mm,
                pyruvate_mM=pyr if v.pyruvate_mm is None else v.pyruvate_mm,
                lactate_mM=0.0 if v.lactate_mm is None else v.lactate_mm,
                oxygen_mM=0.2 if v.oxygen_mm is None else v.oxygen_mm,
            )
            start = (
                start.renew(a, bath, cond)
                if v.restart
                else Culture.start(a, condition=cond, bath=bath)
            )
        until = start.time_h + (24.0 if v.hours is None else v.hours)
        seg = advance(a, start, until, **options)
        controls = None if v.restart else coarse(a.cell, start.condition, [until], rtol=v.rtol)
        summary = record(
            v.output,
            a,
            {"batch": [seg]},
            controls=controls,
            detail=v.detail,
            parameters=dict(
                protocol="batch",
                start_h=start.time_h,
                until_h=until,
                renewed=v.renew,
                **options,
            ),
        )
    for arm, row in summary.items():
        print(
            f"{arm:12}  {row['cells']:9.1f} live    {row['translation_aa_s'] / 1e6:.4f} M aa/cell/s"
            f"    {row['growth_h']:.5f} /h gross"
        )
    print(f"Conditional trajectories and balances saved to {v.output}")


if __name__ == "__main__":
    main()
