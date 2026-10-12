export const styleTabButton = (button) => {
  button.style.border = "1px solid var(--tab-border, #e2e8f0)";
  button.style.borderRadius = "0.2rem 0.2rem 0 0";
  button.style.padding = "0.5rem 1rem";
  button.style.cursor = "pointer";
  button.style.background = "transparent";
  button.style.color = "var(--tab-ink, #0f172a)";
};

export const buildTabbedPanel = ({ tabs = [] } = {}) => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const tabsBar = document.createElement("div");
  tabsBar.style.display = "flex";
  tabsBar.style.gap = "0.6rem";
  tabsBar.style.flexWrap = "wrap";
  tabsBar.style.borderBottom = "1px solid var(--tab-border, #e2e8f0)";
  tabsBar.style.paddingBottom = "0.5rem";

  const content = document.createElement("div");
  const normalized = tabs.map((tab) => ({
    ...tab,
    button: document.createElement("button"),
  }));

  const setActive = (selected) => {
    normalized.forEach((tab) => {
      tab.button.style.borderColor = "var(--tab-border, #e2e8f0)";
      tab.button.style.color = "var(--tab-ink, #0f172a)";
      tab.button.style.borderBottom = "2px solid transparent";
    });
    selected.button.style.borderColor = "var(--tab-active-border, #0ea5a4)";
    selected.button.style.color = "var(--tab-active-ink, #0f766e)";
    selected.button.style.borderBottom = "2px solid var(--tab-active-border, #0ea5a4)";
    content.replaceChildren(selected.panel);
  };

  normalized.forEach((tab) => {
    tab.button.textContent = tab.label;
    styleTabButton(tab.button);
    tab.button.onclick = () => setActive(tab);
    tabsBar.appendChild(tab.button);
  });
  if (normalized.length) {
    setActive(normalized[0]);
  }

  container.appendChild(tabsBar);
  container.appendChild(content);
  return container;
};
