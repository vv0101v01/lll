///|
/// 測試與示範用的小型確定性文字生成器（不內嵌語料）。
/// 以 30 句手寫英文句子（含大小寫、名字、數字、縮寫、-ing／-ed 詞尾）循環組合；
/// 句序由確定性公式決定，同一 reps 必得同一字串。大語料請用 `lm/train`。
pub fn sample_text(reps : Int32) -> String {
  let sents = [
    "The cat sat on the mat.", "Tom and Ann went to school in 2026.", "They were reading a book about the sea.",
    "\"Look at the boats!\" said Ann.", "The dog ran to the park and barked loudly.",
    "In the morning the sun rose over the hills.", "Mother baked bread while Father fixed the gate.",
    "The children played in the garden until dusk.", "What is your name? My name is Lily Chen.",
    "We live near the old bridge in Sha Tin.", "The teacher said, \"Read slowly and think.\"",
    "The fox asked the owl for help; the owl agreed.", "It isn't raining, and we're not tired.",
    "She'll bring three red apples and two oranges.", "The boy was jumping, singing and laughing.",
    "Everything was settled, and the king smiled.", "They walked home, talked about the trip, and planned again.",
    "Grandpa opened the window and listened to the birds.", "Water boiled in the kettle; steam filled the kitchen.",
    "Mary's brother wanted a new bicycle for his birthday.", "On Monday, 3 students finished 12 pages each.",
    "The train left Hong Kong at 7:45 and arrived at noon.", "Scientists observed the stars, measured their light, and recorded it.",
    "Please don't forget the umbrella; it may rain later.", "A little fox lost its way home and cried for hours.",
    "At last the fox found its family under the old oak tree.", "Peter Pan flew over London, past the clock tower.",
    "Students weren't allowed to run in the hallway.", "The museum opened in 1998 and welcomed 40000 visitors.",
    "Everyone was happy, and they sang a song before bed.",
  ]
  let sb = StringBuilder()
  let total = reps * 30
  for k in 0..<total {
    let idx = (k * k + 3 * k) % 30
    sb.write_string(sents[idx])
    sb.write_char(' ')
  }
  sb.to_string()
}
