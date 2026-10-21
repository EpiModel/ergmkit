// Forwards R's routine registration to the Rust library (and keeps the linker
// from dropping it)
void R_init_ergmkit_extendr(void *dll);

void R_init_ergmkit(void *dll) { R_init_ergmkit_extendr(dll); }
