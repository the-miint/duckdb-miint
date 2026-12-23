#pragma once

//! Once, when the extension loads, before any rype, sc or st3 call. In wasm it
//! makes the loading thread the one worker of rayon's global pool
//! (ext/miint-rust-glue/src/lib.rs). Elsewhere it does nothing.
extern "C" void miint_rust_glue_init();

//! Before any call into rype, sc or st3 that does work (anything but freeing,
//! reading an error or reading a field), on the thread that makes it. In wasm,
//! where miint starts no threads, it makes the calling thread the one worker of
//! a rayon pool of its own, so the call's parallel work runs inline; without it,
//! such a call from any thread but the one that loaded miint waits forever
//! (ext/miint-rust-glue/src/lib.rs). Elsewhere it does nothing.
extern "C" void miint_rust_glue_enter_thread();
