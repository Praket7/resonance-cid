/* Interaction patterns from Motion's inView, animate and hover APIs.
   Locally bundled Motion 15.0.2 is distributed under the MIT license. */
(function () {
  "use strict";
  const library = window.Motion;
  const reduced = matchMedia("(prefers-reduced-motion: reduce)");
  const finePointer = matchMedia("(hover: hover) and (pointer: fine)");
  const root = document.documentElement;
  if (!library || reduced.matches) return;
  const { animate, inView, hover, stagger } = library;
  const disposers = [];
  const animations = new Set();
  const touched = new Set();
  const active = new WeakMap();
  let enabled = true;

  function play(node, frames, options = {}) {
    if (!enabled) return;
    const old = active.get(node);
    if (old) { old.stop(); animations.delete(old); }
    touched.add(node);
    const control = animate(node, frames, options);
    active.set(node, control);
    animations.add(control);
    Promise.resolve(control).then(() => animations.delete(control), () => animations.delete(control));
    return control;
  }

  function reset() {
    enabled = false;
    for (const stop of disposers.splice(0)) stop();
    for (const control of animations) control.stop();
    animations.clear();
    for (const node of touched) {
      const control = active.get(node);
      if (control) control.cancel();
      for (const key of ["transform", "opacity", "translate", "scale", "rotate"]) node.style.removeProperty(key);
      node.style.removeProperty("--pointer-opacity");
    }
    for (const node of document.querySelectorAll(".reveal")) {
      node.classList.remove("motion-pending");
      node.classList.add("is-visible");
    }
    root.classList.remove("motion-enhanced");
    delete root.dataset.motionLibrary;
  }

  try {
    root.classList.add("motion-enhanced");
    root.dataset.motionLibrary = "15.0.2";
    const opening = [...document.querySelectorAll(".hero-rule, .hero .entrance")];
    const delays = stagger(.075, { startDelay: .025 });
    opening.forEach((node, index) => {
      play(node, { opacity: [0, 1], y: [17, 0] }, { duration: .8, delay: delays(index, opening.length), ease: [.22, 1, .36, 1] });
    });
    for (const node of document.querySelectorAll(".reveal")) {
      touched.add(node);
      node.style.opacity = "0";
      const stop = inView(node, () => {
        node.classList.add("is-visible");
        play(node, { opacity: [0, 1], y: [24, 0] }, { duration: .76, ease: [.22, 1, .36, 1] });
      }, { amount: .06 });
      disposers.push(stop);
    }
    if (finePointer.matches) {
      for (const node of document.querySelectorAll(".actions a")) {
        const arrow = node.querySelector("span");
        disposers.push(hover(node, () => {
          play(node, { y: -3 }, { type: "spring", stiffness: 330, damping: 25 });
          if (arrow) play(arrow, { x: 3, y: -2 }, { type: "spring", stiffness: 350, damping: 24 });
          return () => {
            play(node, { x: 0, y: 0 }, { type: "spring", stiffness: 330, damping: 25 });
            if (arrow) play(arrow, { x: 0, y: 0 }, { type: "spring", stiffness: 350, damping: 24 });
          };
        }));
      }
      const photo = document.querySelector(".hero-photo");
      const frame = photo && photo.parentElement;
      if (photo && frame) {
        disposers.push(hover(frame, () => {
          play(photo, { scale: 1.035 }, { duration: .8, ease: [.22, 1, .36, 1] });
          return () => play(photo, { scale: 1 }, { duration: .8, ease: [.22, 1, .36, 1] });
        }));
      }
      for (const node of document.querySelectorAll(".pointer-surface")) {
        let bounds = null;
        let raf = 0;
        let point = null;
        const move = (event) => {
          if (event.pointerType !== "mouse") return;
          point = event;
          if (!raf) raf = requestAnimationFrame(() => {
            raf = 0;
            bounds = node.getBoundingClientRect();
            node.style.setProperty("--pointer-x", (point.clientX - bounds.left) + "px");
            node.style.setProperty("--pointer-y", (point.clientY - bounds.top) + "px");
            node.style.setProperty("--pointer-opacity", "1");
          });
        };
        const leave = () => {
          if (raf) cancelAnimationFrame(raf);
          raf = 0;
          node.style.setProperty("--pointer-opacity", "0");
        };
        node.addEventListener("pointermove", move, { passive: true });
        node.addEventListener("pointerleave", leave);
        touched.add(node);
        disposers.push(() => {
          leave();
          node.removeEventListener("pointermove", move);
          node.removeEventListener("pointerleave", leave);
        });
      }
    }
    reduced.addEventListener("change", (event) => { if (event.matches) reset(); });
  } catch (error) {
    reset();
    console.warn("Motion effects unavailable. Static content remains accessible.");
  }
})();
