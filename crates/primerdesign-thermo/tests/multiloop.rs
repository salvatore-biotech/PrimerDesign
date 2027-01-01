//! The linear multiloop form against Table S2.

use primerdesign_thermo::{
    MULTILOOP_A_DG37, MULTILOOP_B_DG37, MULTILOOP_C_DG37, MULTILOOP_OFFSET_DG37, MULTILOOP_TABLE_S2,
};

#[test]
fn linear_form_reproduces_table_s2_where_documented() {
    for (row, values) in MULTILOOP_TABLE_S2.iter().enumerate() {
        let helices = row + 3;
        for (unpaired, table) in values.iter().enumerate() {
            let linear = MULTILOOP_A_DG37
                + MULTILOOP_B_DG37 * unpaired as f64
                + MULTILOOP_C_DG37 * helices as f64;
            let exact = (linear - table - MULTILOOP_OFFSET_DG37).abs() < 1e-9;
            assert_eq!(exact, helices != 4 && unpaired > 0, "{helices} {unpaired}");
        }
    }
}
