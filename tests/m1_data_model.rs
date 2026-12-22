//! Milestone 1 tests: data model, tolerance rules, topology checks (Euler, watertight,
//! orientation), determinism, rollback, lineage queries.

use nano_kernel::err::{Code, NONE};
use nano_kernel::lineage::H;
use nano_kernel::math::{cross, sub, unit, Frame, V3};
use nano_kernel::topo::{Kind, Store, S};

/// Build a polyhedral solid from vertices and faces; each face is a list of loops
/// (first outer, counter-clockwise seen from outside; holes clockwise) of vertex ids.
fn poly(st: &mut Store, pts: &[V3], faces: &[Vec<Vec<usize>>]) -> S {
    let vs: Vec<S> = pts.iter().map(|p| st.vertex(*p, 0.0).unwrap()).collect();
    let mut edges: Vec<((usize, usize), S)> = Vec::new();
    let mut fs = Vec::new();
    for loops in faces {
        let mut wires = Vec::new();
        for lp in loops {
            let mut es = Vec::new();
            for i in 0..lp.len() {
                let (a, b) = (lp[i], lp[(i + 1) % lp.len()]);
                let key = (a.min(b), a.max(b));
                let e = match edges.iter().find(|x| x.0 == key) {
                    Some(x) => x.1,
                    None => {
                        let (p, q) = (pts[key.0], pts[key.1]);
                        let c = st.g.line(p, sub(q, p)).unwrap();
                        let l = nano_kernel::math::dist(p, q);
                        let e = st.edge(c, 0.0, l, vs[key.0], vs[key.1], 0.0).unwrap();
                        edges.push((key, e));
                        e
                    }
                };
                es.push(if a == key.0 { e } else { e.flip() });
            }
            wires.push(st.wire(&es).unwrap());
        }
        // plane from Newell normal of the outer loop
        let o = &loops[0];
        let mut n = [0.0; 3];
        for i in 0..o.len() {
            let (p, q) = (pts[o[i]], pts[o[(i + 1) % o.len()]]);
            n[0] += (p[1] - q[1]) * (p[2] + q[2]);
            n[1] += (p[2] - q[2]) * (p[0] + q[0]);
            n[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        let x = sub(pts[o[1]], pts[o[0]]);
        let s = st.g.plane(Frame::new(pts[o[0]], n, Some(x)).unwrap()).unwrap();
        fs.push(st.face(s, &wires, 0.0).unwrap());
    }
    let sh = st.shell(&fs).unwrap();
    st.solid(&[sh]).unwrap()
}

fn cube_faces() -> Vec<Vec<Vec<usize>>> {
    // vertices: 0..4 bottom (z=0) ccw from above, 4..8 top
    [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]].iter().map(|f| vec![f.to_vec()]).collect()
}
fn cube_pts(s: f64) -> Vec<V3> {
    vec![[0.0, 0.0, 0.0], [s, 0.0, 0.0], [s, s, 0.0], [0.0, s, 0.0], [0.0, 0.0, s], [s, 0.0, s], [s, s, s], [0.0, s, s]]
}

#[test]
fn cube_topology_euler_watertight() {
    let mut st = Store::new();
    let b = poly(&mut st, &cube_pts(10.0), &cube_faces());
    assert_eq!(st.counts(b), [8, 12, 6, 6, 1, 1, 0]);
    let e = st.euler(b);
    println!("cube euler {:?}", e);
    assert_eq!(e.genus, Some(0));
    let r = st.check(b);
    println!("cube check {:?}", r);
    assert!(r.ok());
    assert!(st.watertight(b));
}

#[test]
fn box_with_through_hole_has_genus_1() {
    // outer 0..8 (size 10), inner square hole 8..16 (from 3 to 7), through z
    let mut p = cube_pts(10.0);
    for z in [0.0, 10.0] {
        for (x, y) in [(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0)] {
            p.push([x, y, z]);
        }
    }
    let mut f = cube_faces();
    f[0] = vec![vec![0, 3, 2, 1], vec![8, 9, 10, 11]]; // bottom with hole (hole cw seen from below)
    f[1] = vec![vec![4, 5, 6, 7], vec![12, 15, 14, 13]]; // top with hole
    // hole walls, normals pointing into the hole
    for (a, b) in [(8, 9), (9, 10), (10, 11), (11, 8)] {
        f.push(vec![vec![a, a + 4, b + 4, b]]);
    }
    let mut st = Store::new();
    let s = poly(&mut st, &p, &f);
    let e = st.euler(s);
    println!("holed box euler {:?}", e);
    assert_eq!((e.v, e.e, e.f, e.l), (16, 24, 10, 12));
    assert_eq!(e.genus, Some(1));
    let r = st.check(s);
    println!("holed box check {:?}", r);
    assert!(r.ok());
}

#[test]
fn defects_are_detected() {
    // open shell: drop one face -> 4 free edges
    let mut st = Store::new();
    let mut f = cube_faces();
    f.pop();
    let s = poly(&mut st, &cube_pts(1.0), &f);
    let r = st.check(s);
    println!("open box {:?}", r);
    assert_eq!(r.free_edges, 4);
    assert_eq!(r.first.unwrap().code(), Code::NotClosed);
    assert!(!st.watertight(s));

    // flipped face -> its 4 edges are used twice in the same direction
    let mut st = Store::new();
    let s = poly(&mut st, &cube_pts(1.0), &cube_faces());
    let sh = st.kids(s)[0];
    let mut faces: Vec<S> = st.kids(sh).to_vec();
    faces[2] = faces[2].flip();
    let sh2 = st.shell(&faces).unwrap();
    let s2 = st.solid(&[sh2]).unwrap();
    let r = st.check(s2);
    println!("flipped face {:?}", r);
    assert_eq!(r.bad_orientation, 4);
    assert_eq!(r.first.unwrap().code(), Code::Orientation);
    // the original solid is untouched (non-destructive)
    assert!(st.check(s).ok());

    // non-manifold: the same face used twice -> its edges have 3 uses
    let mut f2 = faces.clone();
    f2[2] = f2[2].flip();
    f2.push(f2[0].flip());
    let sh3 = st.shell(&f2).unwrap();
    let r = st.check(sh3);
    println!("nonmanifold {:?}", r);
    assert_eq!(r.nonmanifold_edges, 4);

    // tolerance rule: vertex tolerance smaller than its edge's tolerance
    let mut st = Store::new();
    let a = st.vertex([0.0; 3], 0.0).unwrap();
    let b = st.vertex([1.0, 0.0, 0.0], 0.0).unwrap();
    let c = st.g.line([0.0; 3], [1.0, 0.0, 0.0]).unwrap();
    let e = st.edge(c, 0.0, 1.0, a, b, 1e-3).unwrap();
    let r = st.check(e);
    println!("tolerance {:?}", r);
    assert_eq!(r.bad_tolerance, 2);
    assert_eq!(r.first.unwrap().code(), Code::Tolerance);
}

#[test]
fn builder_errors_are_structured() {
    let mut st = Store::new();
    let a = st.vertex([0.0; 3], 0.0).unwrap();
    let b = st.vertex([1.0, 0.0, 0.0], 0.0).unwrap();
    let c = st.g.line([0.0; 3], [1.0, 0.0, 0.0]).unwrap();
    // reversed range
    assert_eq!(st.edge(c, 1.0, 0.0, a, b, 0.0).unwrap_err().code(), Code::InvalidArg);
    // wrong kind
    let e = st.edge(c, 0.0, 1.0, a, b, 0.0).unwrap();
    let err = st.edge(c, 0.0, 1.0, e, b, 0.0).unwrap_err();
    assert_eq!((err.code(), err.entity()), (Code::WrongKind, e.0));
    // dangling handle
    assert_eq!(st.edge(c, 0.0, 1.0, S::new(Kind::Vertex, 99), b, 0.0).unwrap_err().code(), Code::InvalidHandle);
    // degenerate edge needs one vertex
    assert_eq!(st.edge(NONE, 0.0, 1.0, a, b, 0.0).unwrap_err().code(), Code::Topology);
    // disconnected wire
    let c2 = st.g.line([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
    let d = st.vertex([5.0, 0.0, 0.0], 0.0).unwrap();
    let f = st.vertex([6.0, 0.0, 0.0], 0.0).unwrap();
    let e2 = st.edge(c2, 5.0, 6.0, d, f, 0.0).unwrap();
    let err = st.wire(&[e, e2]).unwrap_err();
    assert_eq!((err.code(), err.entity(), err.info()), (Code::Topology, e2.0, 1.0));
    // open wire cannot bound a face
    let w = st.wire(&[e]).unwrap();
    let p = st.g.plane(Frame::WORLD).unwrap();
    assert_eq!(st.face(p, &[w], 0.0).unwrap_err().code(), Code::NotClosed);
    // a plane has no natural closed bounds
    assert_eq!(st.face(p, &[], 0.0).unwrap_err().code(), Code::NotClosed);
    // NaN input
    assert_eq!(st.vertex([f64::NAN, 0.0, 0.0], 0.0).unwrap_err().code(), Code::InvalidArg);
}

/// Cylinder r=2 h=5 built like OCCT: 2 circle edges, 1 seam edge with two pcurves.
fn cylinder(st: &mut Store) -> S {
    let f0 = Frame::WORLD;
    let f1 = Frame { o: [0.0, 0.0, 5.0], ..f0 };
    let tau = std::f64::consts::TAU;
    let v0 = st.vertex([2.0, 0.0, 0.0], 0.0).unwrap();
    let v1 = st.vertex([2.0, 0.0, 5.0], 0.0).unwrap();
    let c0 = st.g.conic(f0, 2.0, 2.0).unwrap();
    let c1 = st.g.conic(f1, 2.0, 2.0).unwrap();
    let cs = st.g.line([2.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    let e0 = st.edge(c0, 0.0, tau, v0, v0, 0.0).unwrap();
    let e1 = st.edge(c1, 0.0, tau, v1, v1, 0.0).unwrap();
    let es = st.edge(cs, 0.0, 5.0, v0, v1, 0.0).unwrap();
    let side = st.g.cylinder(f0, 2.0).unwrap();
    // pcurves on the cylinder (u = angle, v = height)
    let p0 = st.g.line2([0.0, 0.0], [1.0, 0.0]).unwrap();
    let p1 = st.g.line2([0.0, 5.0], [1.0, 0.0]).unwrap();
    let ps_a = st.g.line2([tau, 0.0], [0.0, 1.0]).unwrap();
    let ps_b = st.g.line2([0.0, 0.0], [0.0, 1.0]).unwrap();
    st.add_pcurve(e0, side, [p0, NONE]).unwrap();
    st.add_pcurve(e1, side, [p1, NONE]).unwrap();
    st.add_pcurve(es, side, [ps_a, ps_b]).unwrap();
    assert_eq!(st.add_pcurve(es, side, [ps_a, NONE]).unwrap_err().code(), Code::InvalidArg);
    // side loop: bottom circle forward, seam up (u = 2pi), top circle reversed, seam down (u = 0)
    let ws = st.wire(&[e0, es, e1.flip(), es.flip()]).unwrap();
    let fs = st.face(side, &[ws], 0.0).unwrap();
    let pb = st.g.plane(Frame::new([0.0; 3], [0.0, 0.0, -1.0], Some([1.0, 0.0, 0.0])).unwrap()).unwrap();
    let pt = st.g.plane(f1).unwrap();
    let wb = st.wire(&[e0.flip()]).unwrap();
    let wt = st.wire(&[e1]).unwrap();
    let fb = st.face(pb, &[wb], 0.0).unwrap();
    let ft = st.face(pt, &[wt], 0.0).unwrap();
    let sh = st.shell(&[fs, fb, ft]).unwrap();
    assert_eq!(st.pcurve(es, side), Some([ps_a, ps_b]));
    st.solid(&[sh]).unwrap()
}

#[test]
fn cylinder_with_seam() {
    let mut st = Store::new();
    let s = cylinder(&mut st);
    assert_eq!(st.counts(s), [2, 3, 3, 3, 1, 1, 0]);
    let e = st.euler(s);
    println!("cylinder euler {:?} check {:?}", e, st.check(s));
    assert_eq!(e.genus, Some(0));
    assert!(st.watertight(s));
}

#[test]
fn sphere_and_torus_topology() {
    let tau = std::f64::consts::TAU;
    let hp = std::f64::consts::FRAC_PI_2;
    // sphere: seam meridian + two degenerate pole edges
    let mut st = Store::new();
    let sp = st.g.sphere(Frame::WORLD, 3.0).unwrap();
    let n = st.vertex([0.0, 0.0, 3.0], 0.0).unwrap();
    let so = st.vertex([0.0, 0.0, -3.0], 0.0).unwrap();
    let mer = st.g.conic(Frame::new([0.0; 3], [0.0, -1.0, 0.0], Some([1.0, 0.0, 0.0])).unwrap(), 3.0, 3.0).unwrap();
    let seam = st.edge(mer, -hp, hp, so, n, 0.0).unwrap();
    let dn = st.edge(NONE, 0.0, tau, n, n, 0.0).unwrap();
    let ds = st.edge(NONE, 0.0, tau, so, so, 0.0).unwrap();
    let w = st.wire(&[ds, seam, dn.flip(), seam.flip()]).unwrap();
    let f = st.face(sp, &[w], 0.0).unwrap();
    let sh = st.shell(&[f]).unwrap();
    let s = st.solid(&[sh]).unwrap();
    let e = st.euler(s);
    println!("sphere euler {:?} check {:?}", e, st.check(s));
    assert_eq!((e.v, e.e, e.f, e.genus), (2, 1, 1, Some(0)));
    assert!(st.watertight(s));

    // torus: one vertex, two seams, genus 1
    let mut st = Store::new();
    let to = st.g.torus(Frame::WORLD, 5.0, 1.0).unwrap();
    let v = st.vertex([6.0, 0.0, 0.0], 0.0).unwrap();
    let cu = st.g.conic(Frame::WORLD, 6.0, 6.0).unwrap();
    let cv = st.g.conic(Frame::new([5.0, 0.0, 0.0], [0.0, -1.0, 0.0], Some([1.0, 0.0, 0.0])).unwrap(), 1.0, 1.0).unwrap();
    let eu = st.edge(cu, 0.0, tau, v, v, 0.0).unwrap();
    let ev = st.edge(cv, 0.0, tau, v, v, 0.0).unwrap();
    let w = st.wire(&[eu, ev, eu.flip(), ev.flip()]).unwrap();
    let f = st.face(to, &[w], 0.0).unwrap();
    let sh = st.shell(&[f]).unwrap();
    let s = st.solid(&[sh]).unwrap();
    let e = st.euler(s);
    println!("torus euler {:?}", e);
    assert_eq!((e.v, e.e, e.f, e.genus), (1, 2, 1, Some(1)));
    assert!(st.watertight(s));
}

#[test]
fn compound_and_shared_entities() {
    let mut st = Store::new();
    let a = poly(&mut st, &cube_pts(1.0), &cube_faces());
    let b = cylinder(&mut st);
    let c = st.compound(&[a, b, a]).unwrap();
    // a used twice: unique counts do not double
    assert_eq!(st.counts(c), [10, 15, 9, 9, 2, 2, 1]);
    assert!(st.check(c).ok());
    // nested compound
    let c2 = st.compound(&[c, b]).unwrap();
    assert_eq!(st.counts(c2)[6], 2);
    assert_eq!(st.euler(c2).genus, Some(0)); // two genus-0 shells
}

#[test]
fn determinism_and_rollback() {
    let build = || {
        let mut st = Store::new();
        poly(&mut st, &cube_pts(3.0), &cube_faces());
        cylinder(&mut st);
        st
    };
    let (a, b) = (build(), build());
    println!("hash {:016x} {:016x}", a.hash(), b.hash());
    assert_eq!(a.hash(), b.hash());

    let mut st = Store::new();
    let s = poly(&mut st, &cube_pts(1.0), &cube_faces());
    let h0 = st.hash();
    let m = st.mark();
    let tag_before = st.next_tag;
    // add more state, including a pcurve link on an OLD edge
    cylinder(&mut st);
    let old_edge = st.explore(s, Kind::Edge)[0];
    let face_s = st.g.plane(Frame::WORLD).unwrap();
    let l2 = st.g.line2([0.0, 0.0], [1.0, 0.0]).unwrap();
    st.add_pcurve(old_edge, face_s, [l2, NONE]).unwrap();
    assert_ne!(st.hash(), h0);
    st.rollback(m).unwrap();
    st.next_tag = tag_before; // tags are not part of rollback; restore for the hash compare
    assert_eq!(st.hash(), h0);
    assert_eq!(st.pcurve(old_edge, face_s), None);
    assert!(st.check(s).ok());
    // rolling forward to a later mark is rejected
    let mut st2 = Store::new();
    assert!(st2.rollback(m).is_err());
}

#[test]
fn lineage_records_and_queries() {
    let mut st = Store::new();
    let s = poly(&mut st, &cube_pts(1.0), &cube_faces());
    let faces = st.explore(s, Kind::Face);
    let edges = st.explore(s, Kind::Edge);
    let (f0, f1, e0) = (st.tag(faces[0]), st.tag(faces[1]), st.tag(edges[0]));
    // simulated operation: f0 split into two, f1 deleted, edge e0 generates a face
    let op = st.op_begin(7, &[1, 2, 3, 4], &[s]);
    let (n1, n2, n3) = (st.new_tag(), st.new_tag(), st.new_tag());
    st.op_rec(op, H::Modified, f0, n1).unwrap();
    st.op_rec(op, H::Modified, f0, n2).unwrap();
    st.op_rec(op, H::Deleted, f1, 0).unwrap();
    st.op_rec(op, H::Generated, e0, n3).unwrap();
    st.op_end(op, s);
    // second op: n1 and n2 merge into n4
    let op2 = st.op_begin(8, &[], &[s]);
    let n4 = st.new_tag();
    st.op_rec(op2, H::Modified, n1, n4).unwrap();
    st.op_rec(op2, H::Modified, n2, n4).unwrap();
    // records may only be added to the newest op
    assert_eq!(st.op_rec(op, H::Deleted, f0, 0).unwrap_err().code(), Code::Internal);

    assert_eq!(st.modified(op, f0), vec![n1, n2]);
    assert!(st.deleted(op, f1) && !st.deleted(op, f0));
    assert_eq!(st.generated(op, e0), vec![n3]);
    assert_eq!(st.modified(op2, n1), vec![n4]);
    assert_eq!(st.parents(n4), vec![n1, n2]);
    assert_eq!(st.descendants(f0), vec![n1, n2, n4]);
    assert_eq!(st.op_params(op), &[1, 2, 3, 4]);
    // tags are unique and stable
    let mut all: Vec<u32> = (0..st.v.len()).map(|i| st.v[i].tag).chain(st.e.iter().map(|e| e.tag)).chain(st.f.iter().map(|f| f.tag)).collect();
    let n = all.len();
    all.sort();
    all.dedup();
    assert_eq!(all.len(), n);
}

#[test]
fn nurbs_entities_in_topology() {
    // a bicubic Bezier patch face bounded by 4 NURBS edges
    let mut st = Store::new();
    let mut cps = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            cps.push([i as f64, j as f64, ((i * j) % 3) as f64 * 0.2]);
        }
    }
    let s = st.g.bezier_surf([4, 4], &cps, None).unwrap();
    let corner = |i: usize, j: usize| cps[i * 4 + j];
    let vs: Vec<S> = [(0, 0), (3, 0), (3, 3), (0, 3)].iter().map(|&(i, j)| st.vertex(corner(i, j), 0.0).unwrap()).collect();
    let rows: [Vec<V3>; 4] = [
        (0..4).map(|i| corner(i, 0)).collect(),
        (0..4).map(|j| corner(3, j)).collect(),
        (0..4).map(|i| corner(3 - i, 3)).collect(),
        (0..4).map(|j| corner(0, 3 - j)).collect(),
    ];
    let mut es = Vec::new();
    for k in 0..4 {
        let c = st.g.bezier_curve(&rows[k], None).unwrap();
        es.push(st.edge(c, 0.0, 1.0, vs[k], vs[(k + 1) % 4], 0.0).unwrap());
    }
    let w = st.wire(&es).unwrap();
    let f = st.face(s, &[w], 0.0).unwrap();
    let r = st.check(f);
    assert!(r.ok());
    assert_eq!(st.counts(f), [4, 4, 1, 1, 0, 0, 0]);
    let n = unit(cross(sub(corner(3, 0), corner(0, 0)), sub(corner(0, 3), corner(0, 0))), 0.0).unwrap();
    assert_eq!(n, [0.0, 0.0, 1.0]);
}
