/**
 * Isosurface extraction with "naive surface nets": one vertex per grid cell that the surface
 * crosses (average of the edge crossings), one quad per grid edge with a sign change.
 * Produces a smooth, closed, consistently wound triangle mesh. DOM-free.
 *
 * The surface is f = 0; "inside" is f > 0. Normals point outward (along −∇f).
 */

// Cell corners (x, y, z) and the 12 cell edges as corner index pairs.
const CORNERS = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]];
const EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];

/**
 * @param {(x:number, y:number, z:number) => number} field
 * @param {number[]} min  box corner [x, y, z]
 * @param {number[]} max  opposite box corner
 * @param {number[]} res  number of cells along x, y, z
 * @param {Float32Array} [values] field at the grid points (from sampleGrid), if already computed
 * @returns {{ positions: Float32Array, normals: Float32Array, indices: Uint32Array }}
 */
export function surfaceNets(field, min, max, res, values = sampleGrid(field, min, max, res)) {
  const [nx, ny, nz] = res;
  const step = [0, 1, 2].map(a => (max[a] - min[a]) / res[a]);
  const NX = nx + 1, NY = ny + 1;
  const gi = (i, j, k) => i + NX * (j + NY * k);
  const ci = (i, j, k) => i + nx * (j + ny * k);

  // Vertices: one per crossed cell.
  const cellVertex = new Int32Array(nx * ny * nz).fill(-1);
  const positions = [];
  const v = new Float32Array(8);
  for (let k = 0; k < nz; k++) {
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        let inside = 0;
        for (let c = 0; c < 8; c++) {
          const [a, b, d] = CORNERS[c];
          v[c] = values[gi(i + a, j + b, k + d)];
          if (v[c] > 0) inside++;
        }
        if (inside === 0 || inside === 8) continue;
        let px = 0, py = 0, pz = 0, crossings = 0;
        for (const [a, b] of EDGES) {
          if ((v[a] > 0) === (v[b] > 0)) continue;
          const t = v[a] / (v[a] - v[b]);
          px += CORNERS[a][0] + t * (CORNERS[b][0] - CORNERS[a][0]);
          py += CORNERS[a][1] + t * (CORNERS[b][1] - CORNERS[a][1]);
          pz += CORNERS[a][2] + t * (CORNERS[b][2] - CORNERS[a][2]);
          crossings++;
        }
        cellVertex[ci(i, j, k)] = positions.length / 3;
        positions.push(
          min[0] + (i + px / crossings) * step[0],
          min[1] + (j + py / crossings) * step[1],
          min[2] + (k + pz / crossings) * step[2],
        );
      }
    }
  }

  // Faces: a quad around every grid edge whose end points straddle the surface. The four cells
  // are listed counter-clockwise around the edge axis (right-hand rule), so the quad faces +axis;
  // it is reversed when the inside is at the far end, making every face point outward.
  const indices = [];
  const quad = (q, insideFirst) => {
    const [a, b, c, d] = insideFirst ? q : [q[3], q[2], q[1], q[0]];
    indices.push(a, b, c, a, c, d);
  };
  for (let k = 0; k <= nz; k++) {
    for (let j = 0; j <= ny; j++) {
      for (let i = 0; i <= nx; i++) {
        const v0 = values[gi(i, j, k)] > 0;
        if (i < nx && j > 0 && k > 0 && j < ny && k < nz && v0 !== values[gi(i + 1, j, k)] > 0)
          quad([ci(i, j - 1, k - 1), ci(i, j, k - 1), ci(i, j, k), ci(i, j - 1, k)].map(c => cellVertex[c]), v0);
        if (j < ny && i > 0 && k > 0 && i < nx && k < nz && v0 !== values[gi(i, j + 1, k)] > 0)
          quad([ci(i - 1, j, k - 1), ci(i - 1, j, k), ci(i, j, k), ci(i, j, k - 1)].map(c => cellVertex[c]), v0);
        if (k < nz && i > 0 && j > 0 && i < nx && j < ny && v0 !== values[gi(i, j, k + 1)] > 0)
          quad([ci(i - 1, j - 1, k), ci(i, j - 1, k), ci(i, j, k), ci(i - 1, j, k)].map(c => cellVertex[c]), v0);
      }
    }
  }

  // Normals from the field gradient (central differences).
  const h = Math.min(...step) * 0.5;
  const normals = new Float32Array(positions.length);
  for (let p = 0; p < positions.length; p += 3) {
    const [x, y, z] = [positions[p], positions[p + 1], positions[p + 2]];
    let gx = field(x + h, y, z) - field(x - h, y, z);
    let gy = field(x, y + h, z) - field(x, y - h, z);
    let gz = field(x, y, z + h) - field(x, y, z - h);
    const len = Math.hypot(gx, gy, gz) || 1;
    normals[p] = -gx / len;
    normals[p + 1] = -gy / len;
    normals[p + 2] = -gz / len;
  }

  return { positions: new Float32Array(positions), normals, indices: new Uint32Array(indices) };
}

/** Field values at the (res+1)³ grid points, x fastest. */
export function sampleGrid(field, min, max, res) {
  const [nx, ny, nz] = res;
  const step = [0, 1, 2].map(a => (max[a] - min[a]) / res[a]);
  const values = new Float32Array((nx + 1) * (ny + 1) * (nz + 1));
  let idx = 0;
  for (let k = 0; k <= nz; k++)
    for (let j = 0; j <= ny; j++)
      for (let i = 0; i <= nx; i++)
        values[idx++] = field(min[0] + i * step[0], min[1] + j * step[1], min[2] + k * step[2]);
  return values;
}
