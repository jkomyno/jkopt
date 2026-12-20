//! Compile-time checks for const state and workspace constructors.

use jkopt_embedded::{State, Workspace};

const WORKSPACE: Workspace<f32, 2, 2> = Workspace::new();
const STATE: State<f32, 2, 2> = State::new();

const fn const_workspace() -> Workspace<f32, 2, 2> {
    Workspace::new()
}

const fn const_state() -> State<f32, 2, 2> {
    State::new()
}

#[test]
fn constructors_are_const_usable() {
    let workspace: Workspace<f32, 2, 2> = WORKSPACE;
    let state: State<f32, 2, 2> = STATE;
    let _ = (const_workspace(), const_state());
    assert!(state.certified().is_none());
    let _ = workspace;
}
