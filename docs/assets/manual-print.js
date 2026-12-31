(() => {
  const site = new URL(document.body.dataset.siteUrl);
  const chapters = new Map(Array.from(document.querySelectorAll(".chapter"), chapter => [
    new URL(chapter.dataset.pageUrl, site).pathname,
    chapter,
  ]));

  for (const chapter of chapters.values()) {
    const page = new URL(chapter.dataset.pageUrl, site);
    for (const element of chapter.querySelectorAll("[id]")) {
      element.id = `${chapter.id}-${element.id}`;
    }
    for (const detail of chapter.querySelectorAll("details")) detail.open = true;
    for (const permalink of chapter.querySelectorAll(".headerlink")) permalink.remove();
    for (const link of chapter.querySelectorAll("a[href]")) {
      const target = new URL(link.getAttribute("href"), page);
      const destination = target.origin === site.origin && chapters.get(target.pathname);
      link.href = destination
        ? `#${destination.id}${target.hash ? `-${target.hash.slice(1)}` : ""}`
        : target.href;
    }
    for (const image of chapter.querySelectorAll("img[src]")) {
      const target = new URL(image.getAttribute("src"), page);
      if (target.origin === site.origin && target.pathname.startsWith(site.pathname)) {
        image.src = target.pathname.slice(site.pathname.length);
      }
    }
  }
})();
