//! Host-only test asserting one solve performs no heap allocation.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use jkopt_embedded::{
    Inputs, Interval, Mcu, Plan, Point, Selection, State, StaticSolver, Stop, Workspace,
};

struct CountingAllocator;

static ALLOCATIONS: AtomicUsize = AtomicUsize::new(0);
static ARMED: AtomicBool = AtomicBool::new(false);

// SAFETY: every method forwards to the system allocator with its original
// pointer and layout, so the global allocator contract is preserved.
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if ARMED.load(Ordering::SeqCst) {
            ALLOCATIONS.fetch_add(1, Ordering::SeqCst);
        }

        // SAFETY: the caller provides a valid layout for allocation.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, pointer: *mut u8, layout: Layout) {
        // SAFETY: the pointer and layout came from the system allocator.
        unsafe { System.dealloc(pointer, layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        if ARMED.load(Ordering::SeqCst) {
            ALLOCATIONS.fetch_add(1, Ordering::SeqCst);
        }

        // SAFETY: the caller provides a valid layout for allocation.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, pointer: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        if ARMED.load(Ordering::SeqCst) {
            ALLOCATIONS.fetch_add(1, Ordering::SeqCst);
        }

        // SAFETY: the pointer came from the system allocator with this layout.
        unsafe { System.realloc(pointer, layout, new_size) }
    }
}

#[global_allocator]
static GLOBAL: CountingAllocator = CountingAllocator;

fn unlimited() -> u32 {
    1_000_000
}

#[test]
fn one_solve_does_not_allocate_after_setup() {
    let plan = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
        [2, 4],
        [0, 1, 0, 1],
        [1.0, 1.0, 1.0, 3.0],
        [0, 0],
        [],
        [],
        [],
        0.25,
        0.25,
    )
    .expect("valid LP plan");

    let mut workspace = Workspace::<f32, 2, 2>::new();
    let mut state = State::<f32, 2, 2>::new();
    let objective = [-1.0_f32, -2.0];
    let variables = [
        Interval {
            lower: Some(0.0),
            upper: None,
        },
        Interval {
            lower: Some(0.0),
            upper: None,
        },
    ];

    let rows = [
        Interval {
            lower: None,
            upper: Some(4.0),
        },
        Interval {
            lower: None,
            upper: Some(6.0),
        },
    ];

    let cone_offset = [0.0_f32, 0.0];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let mut kernel = Mcu::<_, 2, 2, 4, 0, 0, 20_000>::new(&plan, &mut workspace);

    let mut ticks = unlimited;

    ALLOCATIONS.store(0, Ordering::SeqCst);

    ARMED.store(true, Ordering::SeqCst);

    let feasible = kernel.integer_feasible(
        &inputs,
        &Point {
            x: [1., 1.],
            y: [0.; 2],
        },
        &[0, 1],
        1e-6,
    );
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let report = solver.solve(&inputs, &mut ticks, |_, _| true);
    ARMED.store(false, Ordering::SeqCst);

    let allocations = ALLOCATIONS.load(Ordering::SeqCst);

    assert_eq!(feasible, Ok(true));
    assert_eq!(allocations, 0, "solve allocated {allocations} times");
    assert_eq!(report.stop, Stop::Converged);
    assert_eq!(report.selection, Selection::Fresh);
}
