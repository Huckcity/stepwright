//! IGES 5.3 reader (in progress).
use crate::{model::Model, Error};
pub fn read(_bytes: &[u8]) -> Result<Model, Error> {
    Err(Error::Parse("IGES support not built yet".into()))
}
