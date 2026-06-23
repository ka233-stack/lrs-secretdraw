use ark_serialize::{CanonicalSerialize, Compress, SerializationError};
use ark_std::io::Write;
use ark_std::marker::PhantomData;
use digest::Digest;
use rand::{RngCore, SeedableRng};

pub trait FiatShamirRng: RngCore {
    ///Creat a new 'Self' with an initial input
    fn initialize<'a, T: 'a + CanonicalSerialize>(initial_input: &'a T) -> Self;
    fn absorb<'a, T: 'a + CanonicalSerialize>(&mut self, new_input: &'a T);
}

pub struct SimpleHashFiatShamirRng<D: Digest, R: RngCore + SeedableRng> {
    r: R,
    seed: [u8; 32],
    #[doc(hidden)]
    digest: PhantomData<D>,
}

impl<D: Digest, R: RngCore + SeedableRng> RngCore for SimpleHashFiatShamirRng<D, R> {
    #[inline]
    fn next_u32(&mut self) -> u32 {
        self.r.next_u32()
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.r.next_u64()
    }

    #[inline]
    fn fill_bytes(&mut self, dest: &mut [u8]) {
        self.r.fill_bytes(dest);
    }

    #[inline]
    fn try_fill_bytes(&mut self, dest: &mut [u8]) -> Result<(), ark_std::rand::Error> {
        self.r.try_fill_bytes(dest)
    }
}

impl<D: Digest, R: RngCore + SeedableRng> FiatShamirRng for SimpleHashFiatShamirRng<D, R>
where
    R::Seed: From<[u8; 32]>,
{
    #[inline]
    fn initialize<'a, T: 'a + CanonicalSerialize>(initial_input: &'a T) -> Self {
        let mut bytes = Vec::new();
        initial_input
            .serialize_uncompressed(&mut bytes)
            .expect("serialization failed");
        let digest = D::digest(&bytes);
        let seed: [u8; 32] = digest.as_ref()[..32]
            .try_into()
            .expect("failed to get [u8; 32]");
        let r = R::from_seed(<R::Seed>::from(seed));
        Self {
            r,
            seed: seed,
            digest: PhantomData,
        }
    }

    /// Refresh `self.seed` with new material. Achieved by setting
    /// `self.seed = H(new_input || self.seed)`.
    #[inline]
    fn absorb<'a, T: 'a + CanonicalSerialize>(&mut self, new_input: &'a T) {
        let mut bytes = Vec::new();
        new_input
            .serialize_uncompressed(&mut bytes)
            .expect("serialization failed");
        // Append the current seed to the input bytes
        bytes.extend_from_slice(&self.seed);

        // Hash the combined bytes and convert to [u8; 32]
        let digest = D::digest(&bytes);
        self.seed = digest.as_ref()[..32] // Ensure exactly 32 bytes are taken
            .try_into()
            .expect("failed to get [u8; 32]");

        // Update the RNG with the new seed
        self.r = R::from_seed(<R::Seed>::from(self.seed));
    }
}

pub struct FSInitializeInfo<VK: CanonicalSerialize, ST: CanonicalSerialize> {
    pub vk: VK,
    pub st: ST,
}

impl<VK: CanonicalSerialize, ST: CanonicalSerialize> CanonicalSerialize
    for FSInitializeInfo<VK, ST>
{
    fn serialize_with_mode<W: Write>(
        &self,
        mut writer: W,
        compress: Compress,
    ) -> Result<(), SerializationError> {
        self.vk.serialize_with_mode(&mut writer, compress)?;
        self.st.serialize_with_mode(&mut writer, compress)
    }

    fn serialized_size(&self, compress: Compress) -> usize {
        self.vk.serialized_size(compress) + self.st.serialized_size(compress)
    }

    fn serialize_compressed<W: Write>(&self, writer: W) -> Result<(), SerializationError> {
        self.serialize_with_mode(writer, Compress::Yes)
    }

    fn compressed_size(&self) -> usize {
        self.serialized_size(Compress::Yes)
    }

    fn serialize_uncompressed<W: Write>(&self, writer: W) -> Result<(), SerializationError> {
        self.serialize_with_mode(writer, Compress::No)
    }

    fn uncompressed_size(&self) -> usize {
        self.serialized_size(Compress::No)
    }
}
