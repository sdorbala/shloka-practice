# Shloka practice

A hands-free repeat-after-me page for memorizing shlokas.

- **Kids' page (`index.html`)**: choose a book, then a chapter/kanda/parva, then a shloka. Tap Start and allow the microphone. The page plays each pada, listens to the child repeat it, and moves on when it sounds close to the recording. The number of padas comes from the shloka's entry.
- **Superstar Challenge**: once all padas are done, the child recites the whole shloka alone. The page splits the recitation into padas, gives a star for each one that matches, and points to the pada that needs practice. Stars and "best so far" are kept in that browser.
- **Parent admin (`admin.html`)**: add books, sections and shlokas, set the number of padas (default 4), and record or upload each pada. A shloka can be marked "Same shloka as" another one (for example Mahabharata, Bhishma Parva and Bhagavad Gita 17.20) so it plays the same recordings. Saving commits to this repository with a fine-grained GitHub token (Contents: read and write, this repository only) that stays in that browser.
- **Library**: `library/catalog.json` lists everything; recordings live under `library/<book>/<section>/<shloka>/`.
- `compare.js` holds the sound comparison (MFCC features and dynamic time warping). It adjusts for a child's higher voice by trying several frequency warps (vocal tract length normalisation). It checks overall sound and rhythm, not single syllables.
