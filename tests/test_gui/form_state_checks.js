// Run the page's own restore helpers against the real tool specs.
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");
const specs = JSON.parse(fs.readFileSync(process.argv[3], "utf8"));
const body = html.split(/<script nonce="[^"]*">/)[1].split("</script>")[0];

// Minimal shims: these helpers touch only S and localStorage.
let store = {};
global.localStorage = {
  getItem: (k) => (k in store ? store[k] : null),
  setItem: (k, v) => { store[k] = String(v); },
  removeItem: (k) => { delete store[k]; },
};
const grab = (name) => {
  const i = body.indexOf("function " + name + "(");
  if (i < 0) throw new Error("not found: " + name);
  let depth = 0, j = body.indexOf("{", i);
  for (let k = j; k < body.length; k++) {
    if (body[k] === "{") depth++;
    else if (body[k] === "}" && --depth === 0) return body.slice(i, k + 1);
  }
};
const src = ["initialValues", "initialGroups", "groupsFromValues", "restoreForm",
             "lsGet", "lsSet", "lsDel", "formKey", "saveForm"].map(grab).join("\n");
const S = { workdir: "/work", values: {}, tools: specs };
const FORM_KEY = "mdgui.form.";
let saveTimer = null;
const fn = new Function("S", "FORM_KEY", "localStorage", "setTimeout", "clearTimeout",
  "let saveTimer = null;" + src + "; return {initialValues, groupsFromValues, restoreForm, formKey, saveForm, initialGroups};");
const api = fn(S, FORM_KEY, global.localStorage, (f) => f(), () => {});

let fails = 0;
const check = (label, got, want) => {
  const ok = JSON.stringify(got) === JSON.stringify(want);
  if (!ok) fails++;
  console.log((ok ? "  PASS " : "  FAIL ") + label + "  got=" + JSON.stringify(got) +
    (ok ? "" : " want=" + JSON.stringify(want)));
};

const quick = specs["md_quick"];
// The user picked the SECOND option in both exclusive groups.
const vals = Object.assign(api.initialValues(quick), { input: "/work/p.pdb", ligand_file: "/work/l.sdf" });
const sel = api.groupsFromValues(quick, vals);
const groupDest = (gid) => quick.groups.find(g => g.id === gid).dests;
console.log("md_quick groups:", JSON.stringify(quick.groups.map(g => g.dests)));
check("group 0 selects input (not pdb_id)", sel[0], "input");
check("group 1 selects ligand_file (not ligand_code)", sel[1], "ligand_file");
check("naive initialGroups would be wrong", api.initialGroups(quick)[0], groupDest(0)[0]);

// Round-trip through storage, as a page reload does.
S.values["md_quick"] = vals;
api.saveForm("md_quick");
const restored = api.restoreForm(quick);
check("restored input survives reload", restored.input, "/work/p.pdb");
check("restored groups still point at input", api.groupsFromValues(quick, restored)[0], "input");

// A flag group: md_csv_sort -a/-d.
const sort = specs["md_csv_sort"];
const sv = Object.assign(api.initialValues(sort), { d: true });
console.log("md_csv_sort groups:", JSON.stringify(sort.groups.map(g => g.dests)));
check("flag group selects d", api.groupsFromValues(sort, sv)[0], "d");

// A stale key must not leak across working directories.
store = {};
S.values["md_quick"] = vals; api.saveForm("md_quick");
S.workdir = "/other";
check("other workdir starts clean", api.restoreForm(quick).input, "");

// A removed/renamed flag in a stale store must not come back.
S.workdir = "/work";
store[api.formKey("md_quick")] = JSON.stringify({ input: "/work/p.pdb", gone_flag: "x" });
check("unknown key dropped", "gone_flag" in api.restoreForm(quick), false);

console.log(fails ? "\nFAILURES: " + fails : "\nall checks passed");
process.exit(fails ? 1 : 0);
