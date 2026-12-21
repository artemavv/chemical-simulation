import { buildOrbitalShape, buildOverlapMesh, buildIntersectionMesh } from '../chem/orbitalMeshes.js';

const LOCAL = { shape: buildOrbitalShape, overlap: buildOverlapMesh, intersection: buildIntersectionMesh };

/**
 * Small pool of module Web Workers for mesh building. run(type, args) returns a Promise.
 * Falls back to computing on the main thread if workers are unavailable.
 */
export class MeshWorkers {
  #workers = [];
  #idle = [];
  #queue = [];
  #pending = new Map();
  #nextId = 1;

  constructor(size = Math.max(1, Math.min(4, (navigator.hardwareConcurrency || 2) - 1))) {
    try {
      for (let i = 0; i < size; i++) {
        const worker = new Worker(new URL('../workers/meshWorker.js', import.meta.url), { type: 'module' });
        worker.onmessage = ({ data }) => this.#done(worker, data);
        worker.onerror = event => console.error('mesh worker error', event.message);
        this.#workers.push(worker);
        this.#idle.push(worker);
      }
    } catch (error) {
      console.warn('Web Workers unavailable, building meshes on the main thread', error);
      this.#workers = [];
    }
  }

  run(type, args) {
    if (this.#workers.length === 0) {
      return new Promise(resolve => setTimeout(() => resolve(LOCAL[type](...args)), 0));
    }
    return new Promise((resolve, reject) => {
      this.#queue.push({ id: this.#nextId++, type, args, resolve, reject });
      this.#pump();
    });
  }

  #pump() {
    while (this.#idle.length && this.#queue.length) {
      const job = this.#queue.shift();
      const worker = this.#idle.pop();
      this.#pending.set(job.id, job);
      worker.postMessage({ id: job.id, type: job.type, args: job.args });
    }
  }

  #done(worker, { id, result, error }) {
    const job = this.#pending.get(id);
    this.#pending.delete(id);
    this.#idle.push(worker);
    if (job) (error ? job.reject(new Error(error)) : job.resolve(result));
    this.#pump();
  }
}
