import { test } from 'node:test';
import assert from 'node:assert/strict';
import { surfaceNets } from '../js/chem/isosurface.js';
import { atomicOrbitals, densityThreshold, density, BOHR } from '../js/chem/orbitals.js';

const close = (a, e, tol, msg = '') => assert.ok(Math.abs(a - e) <= tol, `${msg} expected ${e} ± ${tol}, got ${a}`);

function checkClosedAndOutward(mesh, center = [0, 0, 0]) {
  const { positions: P, normals: N, indices: I } = mesh;
  // Closed: every undirected edge belongs to exactly two triangles, with opposite directions.
  const directed = new Map();
  for (let t = 0; t < I.length; t += 3)
    for (let e = 0; e < 3; e++) {
      const a = I[t + e], b = I[t + (e + 1) % 3];
      const key = `${a}>${b}`;
      directed.set(key, (directed.get(key) ?? 0) + 1);
    }
  for (const [key, count] of directed) {
    const [a, b] = key.split('>');
    assert.equal(count, 1, `edge ${key} used twice in the same direction`);
    assert.ok(directed.has(`${b}>${a}`), `edge ${key} has no twin (hole)`);
  }
  // Winding agrees with the outward normals.
  let agree = 0;
  for (let t = 0; t < I.length; t += 3) {
    const [a, b, c] = [I[t], I[t + 1], I[t + 2]].map(i => [P[3 * i], P[3 * i + 1], P[3 * i + 2]]);
    const u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    const n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    const m = [0, 1, 2].map(k => N[3 * I[t] + k]);
    if (n[0] * m[0] + n[1] * m[1] + n[2] * m[2] > 0) agree++;
  }
  assert.ok(agree / (I.length / 3) > 0.99, `winding agrees with normals for ${agree}/${I.length / 3}`);
}

test('sphere: vertices on the surface, normals outward, closed mesh', () => {
  const mesh = surfaceNets((x, y, z) => 1 - (x * x + y * y + z * z), [-1.5, -1.5, -1.5], [1.5, 1.5, 1.5], [30, 30, 30]);
  assert.ok(mesh.indices.length > 1000);
  for (let p = 0; p < mesh.positions.length; p += 3) {
    const r = Math.hypot(mesh.positions[p], mesh.positions[p + 1], mesh.positions[p + 2]);
    close(r, 1, 0.03, 'radius');
    const dot = (mesh.positions[p] * mesh.normals[p] + mesh.positions[p + 1] * mesh.normals[p + 1] + mesh.positions[p + 2] * mesh.normals[p + 2]) / r;
    assert.ok(dot > 0.95, 'normal points outward');
  }
  checkClosedAndOutward(mesh);
});

test('two separate blobs give two closed components', () => {
  const f = (x, y, z) => Math.max(0.36 - ((x - 1) ** 2 + y * y + z * z), 0.36 - ((x + 1) ** 2 + y * y + z * z));
  const mesh = surfaceNets(f, [-2, -1, -1], [2, 1, 1], [40, 20, 20]);
  checkClosedAndOutward(mesh);
  const xs = [];
  for (let p = 0; p < mesh.positions.length; p += 3) xs.push(mesh.positions[p]);
  assert.ok(xs.every(x => Math.abs(Math.abs(x) - 1) <= 0.62), 'vertices near the two blobs only');
});

test('90% boundary of hydrogen 1s has the analytic radius (2.66 a0)', () => {
  const orb = atomicOrbitals('H')[0];
  const { threshold, radius } = densityThreshold(orb, 0.9);
  // P(r < R) = 1 − e^(−2R)(1 + 2R + 2R²) = 0.9  →  R ≈ 2.661 a0
  const R = 2.661 * BOHR;
  close(threshold, density(orb, R, 0, 0), density(orb, R, 0, 0) * 0.08, 'threshold');
  close(radius, R, 0.06, 'radius');
});

test('p orbital boundary surface: two lobes, closed, phase-symmetric', () => {
  const orb = atomicOrbitals('C').find(o => o.id === '2pz');
  const { threshold, radius } = densityThreshold(orb, 0.9);
  const R = radius * 1.15;
  const mesh = surfaceNets((x, y, z) => Math.log(density(orb, x, y, z) + 1e-300) - Math.log(threshold), [-R, -R, -R], [R, R, R], [36, 36, 36]);
  checkClosedAndOutward(mesh);
  let above = 0, below = 0;
  for (let p = 2; p < mesh.positions.length; p += 3) (mesh.positions[p] > 0 ? above++ : below++);
  close(above / (above + below), 0.5, 0.03, 'lobes balanced');
  for (let p = 2; p < mesh.positions.length; p += 3) assert.ok(Math.abs(mesh.positions[p]) > 0.02, 'nodal plane stays empty');
});

test('orbital shape and overlap meshes for N₂: overlap only between the nuclei (phase-matched)', async () => {
  const { buildOrbitalShape, buildOverlapMesh } = await import('../js/chem/orbitalMeshes.js');
  const { analyze } = await import('../js/chem/bonding.js');
  const { buildGeometry } = await import('../js/chem/geometry.js');
  const { bondedOrbitals, partnerOrbital } = await import('../js/chem/bondedOrbitals.js');
  const atoms = [{ id: 1, symbol: 'N', position: [-1, 0, 0] }, { id: 2, symbol: 'N', position: [1, 0, 0] }];
  const an = analyze(atoms), geo = buildGeometry(an, atoms);
  const orbs = bondedOrbitals(an, geo, new Map([[1, 'N'], [2, 'N']]));
  const A = geo.positions.get(1), B = geo.positions.get(2);
  const axis = [0, 1, 2].map(k => B[k] - A[k]);
  const L2 = axis.reduce((s, v) => s + v * v, 0);

  const sigma = orbs.get(1).find(o => o.role === 'sigma');
  const shape = buildOrbitalShape(sigma, 0.9, 40);
  checkClosedAndOutward(shape);
  assert.ok(shape.phases.includes(1) && shape.phases.includes(-1), 'p-type σ orbital has both phases');

  for (const role of ['sigma', 'pi']) {
    const orb = orbs.get(1).find(o => o.role === role);
    const mesh = buildOverlapMesh(orb, A, partnerOrbital(orbs, 1, orb), B);
    assert.ok(mesh && mesh.indices.length > 0, `${role} overlap exists`);
    checkClosedAndOutward(mesh);
    // σ: a lens strictly between the nuclei. π: "sausages" above and below the axis that reach a
    // little past each nucleus (measured ≤ 16 % of the bond length), since p lobes extend behind it.
    const reach = role === 'sigma' ? 0 : 0.25;
    let above = 0, below = 0;
    for (let p = 0; p < mesh.positions.length; p += 3) {
      const d = [0, 1, 2].map(k => mesh.positions[p + k] - A[k]);
      const t = d.reduce((s, v, k) => s + v * axis[k], 0) / L2;
      assert.ok(t > -reach && t < 1 + reach, `${role} overlap vertex at t=${t.toFixed(2)} lies between the nuclei`);
      if (role === 'pi') {
        const side = d.reduce((s, v, k) => s + v * orb.p[k], 0);
        assert.ok(Math.abs(side) > 0.05, 'π overlap stays off the bond axis');
        side > 0 ? above++ : below++;
      }
    }
    if (role === 'pi') close(above / (above + below), 0.5, 0.05, 'π overlap: equal volumes above and below the axis');
  }
});

/** Enclosed volume of a closed, outward-oriented triangle mesh (divergence theorem). */
function meshVolume({ positions: p, indices }) {
  let v = 0;
  for (let t = 0; t < indices.length; t += 3) {
    const [a, b, c] = [indices[t], indices[t + 1], indices[t + 2]].map(i => [p[3 * i], p[3 * i + 1], p[3 * i + 2]]);
    v += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6;
  }
  return v;
}

test('σ clipping: the two O–H bond volumes of water meet at the bisector plane instead of crossing', async () => {
  const { buildOverlapMesh, sigmaClip } = await import('../js/chem/orbitalMeshes.js');
  const { analyze } = await import('../js/chem/bonding.js');
  const { buildGeometry } = await import('../js/chem/geometry.js');
  const { bondedOrbitals, partnerOrbital } = await import('../js/chem/bondedOrbitals.js');
  const atoms = [{ id: 1, symbol: 'O', position: [0, 0, 0] }, { id: 2, symbol: 'H', position: [1, 0, 0.3] },
    { id: 3, symbol: 'H', position: [-0.4, 0, 0.9] }];
  const an = analyze(atoms), geo = buildGeometry(an, atoms);
  const orbs = bondedOrbitals(an, geo, new Map(atoms.map(a => [a.id, a.symbol])));
  const O = geo.positions.get(1);
  const unit = id => { const d = geo.positions.get(id).map((v, k) => v - O[k]); const l = Math.hypot(...d); return d.map(v => v / l); };
  const [d2, d3] = [unit(2), unit(3)];

  const bondTo = (h, own, other, clipped) => {
    const orb = orbs.get(1).find(o => o.role === 'sigma' && o.neighborId === h);
    const clip = clipped ? sigmaClip(O, own, [other]) : [];
    return buildOverlapMesh(orb, O, partnerOrbital(orbs, 1, orb), geo.positions.get(h), undefined, clip);
  };
  const crossing = (mesh, own, other) => {
    let n = 0;
    for (let p = 0; p < mesh.positions.length; p += 3) {
      const u = [0, 1, 2].map(k => mesh.positions[p + k] - O[k]);
      if (u.reduce((s, v, k) => s + v * (own[k] - other[k]), 0) < -0.005) n++;
    }
    return n;
  };

  const plain = bondTo(2, d2, d3, false);
  assert.ok(crossing(plain, d2, d3) > 0, 'unclipped, the O–H volume reaches past the bisector (the reported problem)');

  for (const [h, own, other] of [[2, d2, d3], [3, d3, d2]]) {
    const mesh = bondTo(h, own, other, true);
    checkClosedAndOutward(mesh);
    assert.equal(crossing(mesh, own, other), 0, `bond O–H${h}: no vertex beyond the bisector plane`);
  }
  // Only the part beyond the plane is cut off: most of the lens stays.
  const kept = meshVolume(bondTo(2, d2, d3, true)) / meshVolume(plain);
  assert.ok(kept > 0.85 && kept < 0.995, `clipped volume keeps ${(kept * 100).toFixed(1)} % of the lens`);
});
