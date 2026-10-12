import { buildTabbedPanel } from "./common.js";
import { buildOpenfeAbfePanel } from "./openfe-abfe-panel.js";
import { buildOpenfeRbfeSeptopPanel } from "./openfe-rbfe-septop-panel.js";

export default function FepPage() {
  return buildTabbedPanel({
    tabs: [
      { label: "OpenFE ABFE", panel: buildOpenfeAbfePanel() },
      { label: "OpenFE RBFE SepTop", panel: buildOpenfeRbfeSeptopPanel() },
    ],
  });
}
