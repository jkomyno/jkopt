import {createSolver} from "./jkopt.mjs";

// A fresh Wasm instance owns this worker's complete solver state.
self.onmessage = async ({data: {module, model, settings}}) => {
  try {
    const solver = await createSolver(module);
    const p = typeof model === "string" ? solver.parse(model) : model;
    const result = (settings.method ?? "pdhg") === "pdhg" ?
      await solver.solveAsync(p, settings) : solver.solve(p, settings);
    self.postMessage({result});
  } catch (error) {
    self.postMessage({error: error.message});
  }
};
