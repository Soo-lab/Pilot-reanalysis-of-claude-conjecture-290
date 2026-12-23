// Minimal DOM stub that boots the real web/app.js under node. No jsdom, no port.
// stdin: {web, routes:{url:{status,body}|{reject:true}|{raw:"text",status}}, actions:[...]}
// actions: {type:"submit",path,ref,sample} | {type:"click",id}
//   | {type:"setRoute",url,route}  replace a route before a later load (e.g. a reload)
//   | {type:"snapshot",id}         record an element's textContent at this point
// stdout: {els:{id:{html,text,attrs,hidden}}, log:[...], unhandled:[...], snapshots:[...]}
import { pathToFileURL } from "node:url";
const input = JSON.parse(await new Promise((r) => {
  let s = ""; process.stdin.on("data", (d) => (s += d)); process.stdin.on("end", () => r(s));
}));
const els = new Map(), log = [], unhandled = [], focused = [], snapshots = [];
process.on("unhandledRejection", (e) => unhandled.push(String(e && e.message || e)));

function make(id) {
  let html = "";
  const listeners = {}, attrs = {};
  const el = {
    id, attrs, listeners, textContent: "", value: "", hidden: false,
    classList: { toggle() {} },
    get innerHTML() { return html; },
    set innerHTML(v) {
      html = String(v);
      const sel = /<select id="([^"]+)"[^>]*><option value="([^"]*)"/.exec(html);
      if (sel) get(sel[1]).value = sel[2];
    },
    setAttribute(k, v) { attrs[k] = String(v); },
    getAttribute(k) { return k in attrs ? attrs[k] : null; },
    removeAttribute(k) { delete attrs[k]; },
    addEventListener(t, f) { (listeners[t] ||= []).push(f); },
    focus() { focused.push(id); },
    querySelector() { return { focus() { focused.push(id + " h2"); } }; },
  };
  return el;
}
function get(id) { if (!els.has(id)) els.set(id, make(id)); return els.get(id); }

const docListeners = {};
globalThis.document = {
  getElementById: get,
  addEventListener(t, f) { (docListeners[t] ||= []).push(f); },
  body: { insertAdjacentHTML(_p, h) { get("__body__").innerHTML = h; } },
};
globalThis.fetch = async (url, opts) => {
  log.push({ url, method: (opts && opts.method) || "GET", body: opts && opts.body });
  const r = input.routes[url];
  if (!r || r.reject) throw new TypeError("network down");
  const status = r.status || 200;
  return {
    ok: status >= 200 && status < 300, status,
    json: async () => ("raw" in r ? JSON.parse(r.raw) : r.body),
  };
};
get("check-submit").textContent = "Check lineage";
get("screen-evidence").hidden = true;
const tick = () => new Promise((r) => setTimeout(r, 20));
await import(pathToFileURL(input.web + "/app.js").href);
await tick();
for (const a of input.actions || []) {
  if (a.type === "submit") {
    get("bam-path").value = a.path; get("ref-path").value = a.ref || ""; get("sample-name").value = a.sample || "";
    for (const f of get("check-form").listeners.submit) f({ preventDefault() {} });
  } else if (a.type === "click") {
    for (const f of get(a.id).listeners.click) f({});
  } else if (a.type === "setRoute") {
    input.routes[a.url] = a.route;
  } else if (a.type === "snapshot") {
    snapshots.push(get(a.id).textContent);
  }
  await tick();
}
const out = {};
for (const [id, e] of els) out[id] = { html: e.innerHTML, text: e.textContent, attrs: e.attrs, hidden: e.hidden };
process.stdout.write(JSON.stringify({ els: out, log, unhandled, focused, snapshots }));
