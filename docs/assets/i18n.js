(() => {
  const KEY = "morphbridge-lang";

  // Critical CSS so bilingual hide works even if styles.css is cached stale.
  if (!document.getElementById("morphbridge-i18n-css")) {
    const style = document.createElement("style");
    style.id = "morphbridge-i18n-css";
    style.textContent =
      'html[lang="en"] [data-lang="zh"]{display:none!important;}' +
      'html[lang="zh"] [data-lang="en"]{display:none!important;}';
    document.documentElement.appendChild(style);
  }

  function detect() {
    const saved = localStorage.getItem(KEY);
    if (saved === "en" || saved === "zh") return saved;
    const nav = (navigator.language || "en").toLowerCase();
    return nav.startsWith("zh") ? "zh" : "en";
  }

  function apply(lang) {
    document.documentElement.lang = lang;
    localStorage.setItem(KEY, lang);
    document.querySelectorAll("[data-set-lang]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-set-lang") === lang);
      btn.setAttribute("aria-pressed", btn.getAttribute("data-set-lang") === lang ? "true" : "false");
    });
    const title = document.documentElement.getAttribute(`data-title-${lang}`);
    if (title) document.title = title;
    document.dispatchEvent(new CustomEvent("morphbridge:lang", { detail: { lang } }));
  }

  // Apply ASAP (before DOMContentLoaded) to avoid bilingual flash.
  try {
    apply(detect());
  } catch (_) {
    /* ignore until DOM ready for buttons */
  }

  function ensureSwitcher() {
    if (document.querySelector(".lang-switch")) return;
    const host =
      document.querySelector(".topbar-inner .topbar-right") ||
      document.querySelector(".topbar-inner");
    if (!host) return;
    let right = document.querySelector(".topbar-inner .topbar-right");
    if (!right) {
      right = document.createElement("div");
      right.className = "topbar-right";
      const nav = host.querySelector(".nav");
      if (nav) {
        right.appendChild(nav);
        host.appendChild(right);
      } else {
        host.appendChild(right);
      }
    }
    const box = document.createElement("div");
    box.className = "lang-switch";
    box.setAttribute("role", "group");
    box.setAttribute("aria-label", "Language");
    box.innerHTML =
      '<button type="button" data-set-lang="en" aria-pressed="false">EN</button>' +
      '<button type="button" data-set-lang="zh" aria-pressed="false">中文</button>';
    right.appendChild(box);
  }

  document.addEventListener("click", (ev) => {
    const btn = ev.target.closest("[data-set-lang]");
    if (!btn) return;
    apply(btn.getAttribute("data-set-lang"));
  });

  document.addEventListener("DOMContentLoaded", () => {
    ensureSwitcher();
    apply(detect());
  });

  window.MorphBridgeI18n = { apply, detect };
})();
