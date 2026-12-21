/** Web Worker: builds orbital and overlap meshes off the main thread. */
import { buildOrbitalShape, buildOverlapMesh, buildIntersectionMesh } from '../chem/orbitalMeshes.js';

const JOBS = { shape: buildOrbitalShape, overlap: buildOverlapMesh, intersection: buildIntersectionMesh };

self.onmessage = ({ data: { id, type, args } }) => {
  try {
    const result = JOBS[type](...args);
    const transfer = result ? [result.positions.buffer, result.normals.buffer, result.indices.buffer, result.phases.buffer] : [];
    self.postMessage({ id, result }, transfer);
  } catch (error) {
    self.postMessage({ id, error: String(error?.message ?? error) });
  }
};
