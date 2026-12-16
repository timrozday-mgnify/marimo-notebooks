// Run mapseq.wasm under Node as the browser worker does: inputs copied into MEMFS,
// stdout collected, one module instance per run.
//   node run.mjs <mapseq.mjs> <queries.fasta> <db.fasta> <db.tax> [mapseq args...] > out.mseq
// db.fasta.mscluster is read beside db.fasta; any other argument naming a file (-dropkmers')
// is copied in too. Prints the peak linear memory to stderr.
import { readFileSync, existsSync } from "node:fs";
import { basename } from "node:path";
import { pathToFileURL } from "node:url";

const [modPath, queries, db, tax, ...args] = process.argv.slice(2);
const { default: MAPseq } = await import(pathToFileURL(modPath).href);
const out = [];
const err = [];
const m = await MAPseq({ print: (s) => out.push(s), printErr: (s) => err.push(s), quit: (status) => { throw { status }; } });
m.FS.mkdir("/in");
for (const p of [queries, db, `${db}.mscluster`, tax]) {
  if (existsSync(p)) m.FS.writeFile(`/in/${basename(p)}`, readFileSync(p));
}
const inArgs = args.map((a) => {
  if (!existsSync(a)) return a;
  m.FS.writeFile(`/in/${basename(a)}`, readFileSync(a));
  return `/in/${basename(a)}`;
});
let status = 0;
try {
  status = m.callMain([`/in/${basename(queries)}`, `/in/${basename(db)}`, `/in/${basename(tax)}`, ...inArgs]);
} catch (e) {
  if (e?.status === undefined) throw e;
  status = e.status;
}
process.stdout.write(out.length ? out.join("\n") + "\n" : "");
process.stderr.write(err.join("\n") + "\n");
process.stderr.write(`# wasm peak memory: ${m.HEAPU8.length} bytes\n`);
process.exitCode = status;
