/* The sidebar of the theme is scrolled to the current page when the page loads, and the banner at its top is pinned (custom.css), so the current page can sit
   under the banner. Scroll back until it is just below it. The theme scrolls after the load event, so this is done again a little later. */
function keepCurrentBelowBanner() {
  var scroll = document.querySelector('.wy-side-scroll'), head = document.querySelector('.wy-side-nav-search');
  var current = document.querySelector('.wy-menu-vertical li.current > a');
  if (!scroll || !head || !current) { return; }
  var behind = head.getBoundingClientRect().bottom + 8 - current.getBoundingClientRect().top;
  if (behind > 0) { scroll.scrollTop = Math.max(0, scroll.scrollTop - behind); }
}
window.addEventListener('load', function () {
  keepCurrentBelowBanner();
  setTimeout(keepCurrentBelowBanner, 150);
  setTimeout(keepCurrentBelowBanner, 600);
});
