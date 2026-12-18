// Umbrella staticlib for rype + sylph + sc + st3. Cargo treats the upstream
// crates as rlib dependencies, rustc emits one staticlib that links them through
// a single Rust std, and their `#[no_mangle] extern "C"` symbols survive into
// the archive's export table. `extern crate ... as _` forces the linkage without
// exposing names. Its own code is miint_rust_glue_init and
// miint_rust_glue_enter_thread below.

extern crate rype as _;

#[cfg(feature = "with-sylph")]
extern crate sylph as _;

extern crate sc_capi as _;

#[cfg(feature = "with-st3")]
extern crate st3 as _;

/// Seed rayon's global thread pool with the calling thread, in WASM, where
/// miint starts no threads (docs/internals/embedded-tools.md, "Threads in
/// WASM").
///
/// rype and sc run their parallel work on rayon's global pool. In a WASM build
/// without threads, Emscripten's `pthread_create` stub reports EAGAIN rather
/// than "unsupported" -- the one error rayon falls back to the calling thread
/// on -- so the first parallel call into either crate would panic; in
/// wasm_threads, a thread rayon started could hang. A one-thread pool that *is*
/// the calling thread runs the same work inline, and sc's results do not depend
/// on the thread count.
///
/// Called once when the extension loads, before any rype or sc call. A no-op
/// outside Emscripten, where rayon builds its default pool on first use. A
/// thread other than the loading one needs miint_rust_glue_enter_thread too.
#[no_mangle]
pub extern "C" fn miint_rust_glue_init() {
    #[cfg(target_os = "emscripten")]
    {
        // Err only if a global pool already exists, which is then the one to keep.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .use_current_thread()
            .build_global();
    }
}

/// Make the calling thread the one worker of a rayon pool of its own.
///
/// The global pool miint_rust_glue_init seeds has one worker, the thread that
/// loaded miint, and rayon never has that thread pick up work that another
/// thread sends it. DuckDB-Wasm's threads build calls in from several threads,
/// so a rayon call from any of the others would wait forever. A thread that is
/// the one worker of its own pool runs its rayon work inline instead, as the
/// loading thread does, and no thread is started.
///
/// Called before any rype, sc or st3 call that does work, on the thread that
/// makes it; after a thread's first call it only reads a thread-local. A no-op
/// outside Emscripten, and on a thread that is already a rayon worker: the
/// loading thread, which is every call's thread in a single-threaded build.
#[no_mangle]
pub extern "C" fn miint_rust_glue_enter_thread() {
    #[cfg(target_os = "emscripten")]
    {
        if rayon::current_thread_index().is_none() {
            // Cannot fail: a pool that takes over the current thread starts no
            // thread, and its one error, that the thread is already a worker, is
            // ruled out above.
            if let Ok(pool) = rayon::ThreadPoolBuilder::new()
                .num_threads(1)
                .use_current_thread()
                .build()
            {
                // The thread stays registered as the pool's worker, so the pool
                // must outlive every call on it. rayon leaks the registry of a
                // pool that uses the current thread anyway (its WorkerThread is
                // never freed), so this one lives as long as the module: one
                // small registry per thread that ever calls in. After that
                // thread exits nothing reaches it, and a thread started later
                // in the same Web Worker gets fresh thread-locals
                // (Emscripten's _emscripten_tls_init), so it is not a worker.
                std::mem::forget(pool);
            }
        }
    }
}
