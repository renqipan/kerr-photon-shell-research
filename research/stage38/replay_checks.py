"""Exact interval comparisons used by the read-only Stage 38 subprocesses."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[2]


def historical_hashes():
    results = {}
    for stage in (19,23,24,25,26,27,28):
        base = ROOT/"research"/f"stage{stage}"
        raw = (base/"results/artifact_manifest.json").read_bytes()
        files = json.loads(raw)["sha256"]
        for name,expected in files.items():
            actual = sha256((base/name).read_bytes()).hexdigest()
            assert actual==expected,(stage,name)
        results[stage] = dict(files=len(files),manifest_sha256=sha256(raw).hexdigest())
    return results


def period_and_slopes():
    from stage19_common import B, OUT, arb, decode, digest, load, rows
    from phase_annulus import scene
    from practical_slopes import jacobian

    cert = load(OUT/"ordinary_completeness.json")
    diagnostics = load(OUT/"inherited_period_diagnostic.json")
    assert digest(ROOT/cert["source"])==cert["source_sha256"]
    assert len(cert["charts"])==cert["parts"]==192 and cert["width_parts"]==64
    by_chart = defaultdict(list)
    for box in rows(OUT/"ordinary_completeness_boxes.jsonl.gz"):
        by_chart[box["chart"]].append(box)
    assert sum(map(len,by_chart.values()))==cert["slope_boxes"]==24576
    sc = scene()
    fresh_periods = fresh_boxes = 0
    for index,chart in enumerate(cert["charts"]):
        assert chart["index"]==index
        x = decode(chart["x_exact"])
        low,high = (decode(chart[name]) for name in ("log_low_exact","log_high_exact"))
        assert decode(chart["full_band_period_exact"])>0
        assert decode(chart["low_width_N_lower_exact"])>21
        assert decode(chart["high_width_N_upper_exact"])<19
        assert high.exp()<arb(".01")
        if index:
            assert chart["x_low_exact"]==cert["charts"][index-1]["x_high_exact"]
        boxes = by_chart[index]
        for sign in (-1,1):
            ordered = [box for box in boxes if box["sign"]==sign]
            assert [box["width_index"] for box in ordered]==list(range(64))
            assert ordered[0]["log_low_exact"]==chart["log_low_exact"]
            assert ordered[-1]["log_high_exact"]==chart["log_high_exact"]
            assert all(a["log_high_exact"]==b["log_low_exact"] for a,b in zip(ordered,ordered[1:]))
            assert all(decode(box["slope_lower_exact"])>0 for box in ordered)
            if index not in (0,95,191):
                continue
            for j in (0,31,63):
                left,right = (decode(ordered[j][key]) for key in ("log_low_exact","log_high_exact"))
                w=B.interval(left.exp().lower(),right.exp().upper())
                m,_,_,_=jacobian(sc,(x/sc.eps).log(),w,float(x.mid()),sign)
                assert m>0
                fresh_boxes+=1
        if index in (0,95,191):
            period=B.angular(sc.k,x,B.interval(0,arb(".01")).nonnegative_part(),sc.angle)["T"]
            lam_lo=B.N_meanvalue(sc.k,x,low.exp())*B.angular_base(sc.k,x,low.exp())["T"]
            lam_hi=B.N_meanvalue(sc.k,x,high.exp())*B.angular_base(sc.k,x,high.exp())["T"]
            assert lam_lo.lower()/period.upper()>21
            assert lam_hi.upper()/period.lower()<19
            fresh_periods+=1
    return dict(charts=len(cert["charts"]),stored_slope_boxes=cert["slope_boxes"],
                freshly_recomputed_period_charts=fresh_periods,freshly_recomputed_slope_boxes=fresh_boxes,
                historical_failed_diagnostic=diagnostics.get("all_passed"))


def stage25():
    from stage25_common import OUT, arb, decode, load
    import finite_audit
    import source_window
    import window
    geometric = window.calculate()
    source = source_window.calculate()
    assert geometric==load(OUT/"geometric_window.json")
    assert source==load(OUT/"source_window.json")
    finite=finite_audit.calculate()
    assert finite==load(OUT/"finite_audit.json")
    for row in geometric["records"]:
        assert decode(row["error_upper_exact"])<arb(row["target"])
    for row in source["records"]:
        assert decode(row["relative_at_threshold_upper_exact"])<arb(row["target"])
    return dict(geometric_rows=len(geometric["records"]),source_rows=len(source["records"]),
                saved_direct_phase_leaves=finite["direct_phase_leaves"])


def stage27():
    from stage27_common import OUT,load
    from audit import verify
    from relative_speed import calculate
    report=verify()
    assert calculate()==load(OUT/"relative_speed.json")
    report["relative_speed_recomputed"]=True
    return report


def stationary_endpoints():
    from stage15_common import OUT,arb,decode,digest,load
    from complement_phase import phase_derivative,root

    proof=load(OUT/"complement_continuation.json")
    archived=load(OUT/"complement_phase.json")["records"]
    assert proof["endpoint_sha256"]==digest(OUT/"complement_phase.json")
    assert len(proof["boxes"])==64 and len(proof["junctions"])==63
    for box in proof["boxes"]:
        for key in ("left_residual_exact","negative_Ev_lower_exact","theta_exact","screen_density_exact"):
            assert decode(box[key])>0
        assert decode(box["right_residual_exact"])<0
        assert decode(box["up_exact"])<1
    for junction in proof["junctions"]:
        assert decode(junction["left_residual_exact"])>0
        assert decode(junction["right_residual_exact"])<0
    freshly=[]
    for order,row in enumerate(archived):
        args = [decode(row[k]) for k in ("k_exact","x_exact","angle_exact")]
        phase=decode(row["t_exact"])
        w,_=root(*args,20,-1,phase)
        values=phase_derivative(*args[:2],w,args[2],20,-1,phase)
        sign=1 if order==0 else -1
        assert sign*values["speed"]>0 and values["Ev"]<0
        assert values["speed"].overlaps(decode(row["fields"]["speed"]))
        freshly.append(str(values["speed"]))
    return dict(fresh_endpoint_slopes=freshly,saved_continuation_boxes=64,saved_junctions=63,
                consequence="Opposite azimuth speeds on a joined geometric event branch.")


def outward_rounding():
    from stage28_common import arb,decode
    paths=ROOT/"research"
    stage23=json.loads((paths/"stage23/results/polynomial_closure.json").read_text())
    stage27=json.loads((paths/"stage27/results/relative_speed.json").read_text())["results"]["cap"][1]
    stage28=json.loads((paths/"stage28/results/joint_window.json").read_text())["rows"][1]
    checks=[]
    for stage,text,exact,amplitude,target in [
        (23,"2.8687126243e-95",stage23["kappa_threshold_lower_exact"],2605571,None),
        (27,"1.7317228272e-19",stage27["threshold_exact"],130,".10"),
        (28,"2.5767571091e-18",stage28["threshold_exact"],82,".10"),
    ]:
        threshold=arb(text)
        assert threshold.upper()<decode(exact).lower()
        error=(amplitude*(threshold.log()/6).exp()).upper()
        if target is not None:
            assert error<arb(target)
        checks.append(dict(stage=stage,printed_threshold=text,error_upper=str(error)))
    cap=json.loads((paths/"stage28/results/source.json").read_text())
    lower,upper=arb("0.02789957"),arb("0.05000991")
    assert lower.upper()<arb(cap["source_fraction_lower"]).lower()
    assert upper.lower()>arb(cap["source_fraction_upper"]).upper()
    return dict(printed_threshold_checks=checks,printed_cap_percent=["2.789957","5.000991"],
                cap_endpoints_enclosed=True)


def inner_fold_branches():
    from stage28_common import B,OUT,arb,decode,digest,load,rows
    from inner_support import bracket,setup,width_proposal
    from cases import partition

    cert=load(OUT/"inner_085.json")
    source=OUT/"inner_085.jsonl.gz"
    assert digest(source)==cert["sha256"]
    leaves=rows(source)
    assert len(leaves)==cert["leaves"]==384
    pieces=partition(leaves,cert["label_interval"],cert["initial_parts"],cert["max_depth"],("left","right"))
    assert pieces[0][0]==0 and pieces[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(pieces,pieces[1:]))
    paired=[]
    mass=arb(0)
    labels=arb(0)
    for leaf in leaves:
        left,right=map(decode,(leaf["left"],leaf["right"]))
        span=right-left
        assert span>0
        tubes=leaf["roots"]
        for tube in tubes:
            assert decode(tube["positive"])>0 and decode(tube["negative"])<0 and decode(tube["ev"])<0
            assert decode(tube["density"])>0 and decode(tube["x"])<arb(".002")
        mass += span*sum((decode(tube["density"]).lower() for tube in tubes),arb(0))
        if len(tubes)==2:
            assert [root["sign"] for root in tubes]==[-1,1]
            assert decode(tubes[0]["lo"])>decode(tubes[1]["hi"])
            paired.append(leaf)
            labels+=span
    assert mass.lower().overlaps(arb(cert["lower"]))
    assert labels.lower().overlaps(arb(cert["disjoint_root_label_measure_lower"]))
    _,scene,_=setup(cert["case"])
    for leaf in (paired[0],paired[len(paired)//2],paired[-1]):
        left,right=map(decode,(leaf["left"],leaf["right"]))
        z=B.interval(left.lower(),right.upper()).nonnegative_part()
        fresh=[bracket(scene,z,left,right,sign,width_proposal(scene,(left+right)/2,sign)) for sign in (-1,1)]
        assert decode(fresh[0]["lo"])>decode(fresh[1]["hi"])
    return dict(saved_leaves=len(leaves),paired_leaves=len(paired),fresh_tiles=3,
                disjoint_label_measure=cert["disjoint_root_label_measure_lower"],positive_midpoint_mass_lower=cert["lower"])
