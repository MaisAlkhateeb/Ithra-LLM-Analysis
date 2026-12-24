# Extract the exact provider text, without assuming that every survey instruction is in the key.
source("R/common.R")
book <- get_cache("book")
keys <- c("Q2026_AISCREEN1","Q2023ET8_NEW","Q2026_AISCREEN2",raw_items)
txt <- unname(book$q[keys]); stopifnot(!anyNA(txt))
write_out(data.frame(Field=keys,As_in_key=txt,
   Question=sub("^[A-Za-z0-9_]+: +","",txt)), "M4B/wording.csv")
original <- c("It helps me feel less alone, reducing the need to talk to others",
              "I use it solely as a tool, not to express my feelings or expect it to understand me")
write_out(data.frame(Item=c("R11","R12"),Provisional_match=c("RD6","RD5 (reverse worded)"),
    LLM_D12=original,Ithra=sub(" - To what extent.*","",sub("^.*?: +","",txt[8:9],perl=TRUE)),
    Change=c("Retains less need for human conversation but omits loneliness.",
             "Affirms feeling understood and omits exclusive task use. The direction of the wording changes."),
    Analysis="Codes 1 to 4 become 5 minus the code once. Exclude DK from observed analyses.",
    Reference="https://arxiv.org/pdf/2506.06874#page=32"),"M4B/wording_R11_R12.csv")
q <- data.frame(For=c("Raian and Ala","Sync","Sync","Sync","Sync","Sameha","Ala"),
 Question=c("Can you confirm the RD6 to R11 and RD5 to R12 correspondence and the intended four-category response scale?",
 "Were participants instructed to think of one particular AI tool or the model they used most often? Please provide the introduction and full R8 text.",
 "Was prior use skipped for familiarity codes 4 and 5? Was the relational module shown only after Yes? Were any technical incidents reported?",
 "Did DK mean uncertainty or inapplicability? Was any treatment of partial responses specified?",
 "Which country-specific cells, targets, rounding and trimming rules were used for allwt?",
 "Should we use the age-adjusted models with country fixed effects or mixed models for each item and the observed total?",
 "How should we present pooled R9 and R12 associations alongside the within-country synthesis and its heterogeneity?"),
 Status="Open")
write_out(q,"M4B/questions_for_review.csv")
